// cattle_wgs_sim.cpp - phased WGS genotypes for cattle founders and their progeny
//
// Author:  Roy Costilla, Cawthron Institute, New Zealand
// Version: 1.1
// Date:    December 2026
//
// Build:  g++ -O3 -march=native -std=c++17 -fopenmp cattle_wgs_sim.cpp -lz -o cattle_wgs_sim
// Run:    ./cattle_wgs_sim --out full --threads 32        (defaults = 5000 founders, 30000 progeny, 10M SNPs)
// Help:   ./cattle_wgs_sim --help
// Output: <out>.founders.vcf.gz  <out>.progeny.vcf.gz (BGZF, tabix-ready)  <out>.pedigree.tsv  <out>.info.txt
//
// Model
//  * 29 autosomes (ARS-UCD1.2 lengths), SNPs allocated in proportion to length.
//  * Founder haplotypes are mosaics of --ancestors ancestral haplotypes; segment lengths are
//    exponential with mean --seg-kb. LD among ancestral haplotypes decays over --ld-kb.
//    MAF of ancestral alleles has density ~ 1/p.
//  * Founders 1..--sires are male, the rest female. Each progeny gets a random sire and dam.
//  * Meiosis: Poisson(length in Morgans) crossovers per chromosome, 1 cM/Mb, no interference.
//  * GT is paternal|maternal in progeny.
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <random>
#include <string>
#include <vector>
#include <omp.h>
#include <zlib.h>
using std::string; using std::vector;

static const int CHRLEN[29] = {158534110,136231102,121005158,120000601,120089316,117806340,110682743,
 113319770,105454467,103308737,106982474,87216183,83472345,82403003,85007780,81013979,73167244,65820629,
 63449741,71974595,69862954,60773035,52498615,62317253,42350435,51992305,45612108,45940150,51098607};

#define SIM_AUTHOR  "Roy Costilla, Cawthron Institute, New Zealand"
#define SIM_VERSION "1.1"
#define SIM_DATE    "Dec 2026"     // date of this version

static void die(const string& m){ fprintf(stderr,"error: %s\n",m.c_str()); exit(1); }

// option values: the whole text must be a number, so 1e6, 30k or 5,000 are errors rather than misread
static long to_int(const string& opt,const char* v){
  char* e; errno=0; long x=strtol(v,&e,10);
  if(e==v||*e||errno) die(opt+" needs a whole number written in digits, got '"+v+"'");
  return x;
}
static double to_num(const string& opt,const char* v){
  char* e; double x=strtod(v,&e);
  if(e==v||*e||!std::isfinite(x)) die(opt+" needs a number, got '"+v+"'");
  return x;
}
static uint64_t to_seed(const string& opt,const char* v){
  char* e; errno=0; uint64_t x=strtoull(v,&e,10);
  if(*v<'0'||*v>'9'||*e||errno) die(opt+" needs a whole number of 0 or more, got '"+v+"'");
  return x;
}

// compress a buffer into a series of BGZF blocks appended to out
static void bgzf(const char* in, size_t n, string& out, int level){
  const size_t MAXIN=65280; unsigned char buf[70000];
  z_stream z{}; if(deflateInit2(&z,level,Z_DEFLATED,-15,8,Z_DEFAULT_STRATEGY)!=Z_OK) die("zlib init");
  for(size_t off=0; off<n; off+=MAXIN){
    size_t len=std::min(MAXIN,n-off); deflateReset(&z);
    z.next_in=(Bytef*)in+off; z.avail_in=len; z.next_out=buf; z.avail_out=sizeof(buf);
    if(deflate(&z,Z_FINISH)!=Z_STREAM_END) die("deflate");
    size_t c=z.total_out; uint32_t bsize=c+25, crc=crc32(crc32(0,nullptr,0),(const Bytef*)in+off,len), isz=len;
    unsigned char h[18]={31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,(unsigned char)bsize,(unsigned char)(bsize>>8)};
    out.append((char*)h,18); out.append((char*)buf,c);
    for(uint32_t v:{crc,isz}) for(int k=0;k<4;k++) out.push_back(char(v>>(8*k)));
  }
  deflateEnd(&z);
}
static void put(FILE* f,const string& s){ if(fwrite(s.data(),1,s.size(),f)!=s.size()) die("write failed (disk full?)"); }

struct Event{ uint32_t snp, hap, src; };   // from SNP index 'snp' on, haplotype 'hap' copies 'src'

static const char HELP[]=R"HELP(
********************************************************************
cattle_wgs_sim 
Simulate phased WGS genotypes for cattle founders and their progeny
Version 1.1 (Dec 2026) 
Author: Roy Costilla, Cawthron Institute, New Zealand
********************************************************************

USAGE
  ./cattle_wgs_sim [--option value ...]
  ./cattle_wgs_sim -h | --help

  Every option except -h/--help takes a value, separated by a space (not '=').
  Run with no options, it simulates the full default set, which needs about 63 GB of disk.

POPULATION                                                      default
  --founders N    number of founders (parents)                     5000
  --sires N       how many founders are male; 0 < N < founders      250
  --progeny N     number of offspring, random sire x dam          30000

GENOTYPES
  --snps N        total SNPs on 29 autosomes (at least 29)     10000000
  --ancestors K   ancestral haplotypes behind the founders         1024
  --seg-kb X      mean length of founder haplotype segments (kb)    500
  --ld-kb X       distance over which ancestral LD decays (kb);     250
                  larger values give longer-range LD

RUN AND OUTPUT
  --out PREFIX    prefix for the output files                       sim
  --seed N        random seed                                      2026
  --threads N     number of threads                      all available
  --level 0-9     compression level (0 = none, 9 = smallest)          4

OUTPUT FILES
  PREFIX.founders.vcf.gz   founders FND000001..., phased GT
  PREFIX.progeny.vcf.gz    progeny  PRG000001..., GT is paternal|maternal
  PREFIX.pedigree.tsv      id, sire, dam, sex (founders 1..sires are male)
  PREFIX.info.txt          author, version, run date and data simulated
  The same information is printed at the start and put in the VCF headers.
  Existing files with the same names are overwritten.

EXAMPLES
  # 1. Quick test run
  ./cattle_wgs_sim --out test --founders 500 --sires 25 --progeny 2000 --snps 5000

  # 2. Full data set: 5000 founders, 30000 progeny, 10 million SNPs
  ./cattle_wgs_sim --out full --threads 32

  # 3. HD-chip-sized SNP count (rare variants included, unlike a real chip)
  ./cattle_wgs_sim --out demo700k --snps 700000

  # 4. Few sires, large half-sib families
  ./cattle_wgs_sim --out halfsib --sires 50 --snps 50000

  # 5. An independent replicate
  ./cattle_wgs_sim --out rep2 --snps 50000 --seed 2027

  # 6. Longer-range LD
  ./cattle_wgs_sim --out highld --snps 700000 --ld-kb 500 --seg-kb 1000

  # 7. Index the output for region queries (needs tabix)
  tabix -p vcf full.founders.vcf.gz
  tabix -p vcf full.progeny.vcf.gz

NOTES
  The same build, seed and options give the same genotypes and pedigree,
  for any --threads. The run date in the VCF headers will differ.
  Runs that differ only in --snps are separate simulations: the smaller
  SNP set is not a subset of the larger one.
  Autosomes only; no selection, missing calls or sequencing errors.
)HELP";

int main(int argc,char**argv){
  long nfound=5000, nsire=250, nprog=30000, nsnp=10000000, K=1024; double segkb=500, ldkb=250;
  uint64_t seed=2026; long threads=omp_get_max_threads(), level=4; string out="sim";
  for(int i=1;i<argc;i+=2)   // help wins wherever it is an option name
    if(!strcmp(argv[i],"-h")||!strcmp(argv[i],"--help")){ fputs(HELP,stdout); return 0; }
  for(int i=1;i<argc;i+=2){
    string a=argv[i]; if(i+1>=argc) die("missing value for "+a+" (see --help)"); const char* v=argv[i+1];
    if(a=="--founders") nfound=to_int(a,v); else if(a=="--sires") nsire=to_int(a,v); else if(a=="--progeny") nprog=to_int(a,v);
    else if(a=="--snps") nsnp=to_int(a,v); else if(a=="--ancestors") K=to_int(a,v); else if(a=="--seg-kb") segkb=to_num(a,v);
    else if(a=="--ld-kb") ldkb=to_num(a,v); else if(a=="--seed") seed=to_seed(a,v); else if(a=="--threads") threads=to_int(a,v);
    else if(a=="--level") level=to_int(a,v); else if(a=="--out") out=v; else die("unknown option "+a+" (see --help)");
  }
  if(nsire<1||nsire>=nfound) die("need 0 < sires < founders");
  if(K<2||nsnp<29||segkb<=0||ldkb<=0||nprog<1||threads<1) die("bad parameter");
  if(threads>4096) die("--threads is too large");
  if(level<0||level>9) die("--level must be 0 to 9");
  omp_set_num_threads(threads);

  // allocate SNPs to chromosomes (exact total)
  double total=0; for(int l:CHRLEN) total+=l;
  long per[29]; double cum=0; long prev=0;
  for(int c=0;c<29;c++){ cum+=CHRLEN[c]; long e=llround(nsnp*cum/total); per[c]=e-prev; prev=e; }

  // run information: printed, saved to <out>.info.txt and copied into the VCF headers
  char today[11]; time_t now=time(nullptr); strftime(today,sizeof today,"%Y-%m-%d",localtime(&now));
  auto num=[](double x){ char b[32]; snprintf(b,sizeof b,"%.15g",x); return string(b); };
  const std::pair<const char*,string> meta[]={
    {"author",SIM_AUTHOR}, {"version",SIM_VERSION}, {"version_date",SIM_DATE}, {"run_date",today},
    {"founders",std::to_string(nfound)}, {"sires",std::to_string(nsire)}, {"dams",std::to_string(nfound-nsire)},
    {"progeny",std::to_string(nprog)}, {"snps",std::to_string(nsnp)}, {"autosomes","29 (ARS-UCD1.2 lengths)"},
    {"ancestors",std::to_string(K)}, {"seg_kb",num(segkb)}, {"ld_kb",num(ldkb)}, {"seed",std::to_string(seed)}};
  FILE* info=fopen((out+".info.txt").c_str(),"w"); if(!info) die("cannot open output");
  printf("cattle_wgs_sim: data to be simulated\n");
  for(const auto& m:meta){ printf("  %-13s %s\n",m.first,m.second.c_str()); fprintf(info,"%s\t%s\n",m.first,m.second.c_str()); }
//  printf("  %-13s %.3g (SNPs x animals)\n","genotypes",(double)nsnp*(nfound+nprog));
  printf("  %-13s %s.{founders.vcf.gz,progeny.vcf.gz,pedigree.tsv,info.txt}\n","outputs",out.c_str());
  fflush(stdout);
  if(fclose(info)) die("write failed");

  // pedigree
  std::mt19937_64 prng(seed);
  std::uniform_int_distribution<long> ps(0,nsire-1), pd(nsire,nfound-1);
  vector<uint32_t> sire(nprog), dam(nprog);
  for(long i=0;i<nprog;i++){ sire[i]=ps(prng); dam[i]=pd(prng); }
  FILE* ped=fopen((out+".pedigree.tsv").c_str(),"w"); if(!ped) die("cannot open output");
  fprintf(ped,"id\tsire\tdam\tsex\n");
  for(long i=0;i<nfound;i++) fprintf(ped,"FND%06ld\t0\t0\t%c\n",i+1,i<nsire?'M':'F');
  for(long i=0;i<nprog;i++) fprintf(ped,"PRG%06ld\tFND%06u\tFND%06u\t%c\n",i+1,sire[i]+1,dam[i]+1,(prng()&1)?'M':'F');
  if(ferror(ped)|fclose(ped)) die("write failed (disk full?)");

  FILE* ff=fopen((out+".founders.vcf.gz").c_str(),"wb"); FILE* fp=fopen((out+".progeny.vcf.gz").c_str(),"wb");
  if(!ff||!fp) die("cannot open output");
  for(int which=0;which<2;which++){
    string h="##fileformat=VCFv4.2\n##fileDate="+string(today,4)+string(today+5,2)+string(today+8,2)+"\n##source=cattle_wgs_sim_v" SIM_VERSION "\n";
    for(const auto& m:meta) h+="##"+string(m.first)+"="+m.second+"\n";
    for(int c=0;c<29;c++) h+="##contig=<ID="+std::to_string(c+1)+",length="+std::to_string(CHRLEN[c])+">\n";
    h+="##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    long n=which?nprog:nfound; char id[32];
    for(long i=0;i<n;i++){ snprintf(id,sizeof id,"\t%s%06ld",which?"PRG":"FND",i+1); h+=id; }
    h+="\n"; string z; bgzf(h.data(),h.size(),z,level); put(which?fp:ff,z);
  }

  const long nfh=2*nfound, nph=2*nprog, W=(nfh+63)/64, AW=(K+63)/64;
  double t0=omp_get_wtime();
  for(int c=0;c<29;c++){
    long M=per[c]; if(M==0) continue;
    if(M>CHRLEN[c]/2) die("too many SNPs");
    std::mt19937_64 r(seed*1000003ULL+c+1);
    std::uniform_real_distribution<double> U(0,1);
    // unique sorted positions
    vector<int> pos; std::uniform_int_distribution<int> P(1,CHRLEN[c]);
    while((long)pos.size()<M){ for(long k=pos.size();k<M;k++) pos.push_back(P(r));
      std::sort(pos.begin(),pos.end()); pos.erase(std::unique(pos.begin(),pos.end()),pos.end()); }
    auto snp_at=[&](double bp){ return (uint32_t)(std::lower_bound(pos.begin(),pos.end(),bp)-pos.begin()); };

    // ancestral haplotypes (SNP-major bits)
    vector<uint64_t> anc((size_t)M*AW,0); vector<uint32_t> perm(K); for(long k=0;k<K;k++) perm[k]=k;
    vector<char> ref(M), alt(M);
    // perm = ordering of ancestral haplotypes along the chromosome. Carriers of an allele are a
    // contiguous run in that ordering; the ordering is reshuffled with distance, so LD decays.
    double owed=0; int lastpos=0; struct Clade{long n,start; bool flip;} recent[8]={};
    double pmin=1.0/K;
    for(long s=0;s<M;s++){
      owed+=0.5*K*(pos[s]-lastpos)/(ldkb*1000); lastpos=pos[s];
      for(;owed>=1;owed-=1) std::swap(perm[r()%K],perm[r()%K]);
      // a new allele clade (start, size, flip), or with probability 0.3 one shared with a recent SNP
      Clade cl;
      if(s>=8 && U(r)<0.3) cl=recent[r()%8];
      else{ double p=pmin*std::pow(0.5/pmin,U(r)); cl.n=std::max(1L,std::min(K-1,(long)llround(p*K)));
            long w=1; while(w<cl.n) w*=2; cl.start=(r()%std::max(1L,K/w))*w; cl.flip=U(r)<0.1; }
      recent[s%8]=cl;
      for(long k=0;k<K;k++){ bool in=(k-cl.start+K)%K<cl.n; if(in!=cl.flip) anc[s*AW+(perm[k]>>6)]|=1ULL<<(perm[k]&63); }
      static const char B[]="ACGT"; int a=r()&3; int b=(r()%3<2)?(a^2):(a^(r()&1?1:3)); ref[s]=B[a]; alt[s]=B[b];
    }

    // founder mosaics
    vector<uint32_t> cur(nfh); vector<Event> ev;
    std::exponential_distribution<double> seg(1.0/(segkb*1000));
    for(long h=0;h<nfh;h++){ cur[h]=r()%K;
      for(double x=seg(r); x<CHRLEN[c]; x+=seg(r)){ uint32_t s=snp_at(x), src=r()%K; if(s<M) ev.push_back({s,(uint32_t)h,src}); } }
    auto bysnp=[](const Event&a,const Event&b){ return a.snp<b.snp; };
    std::stable_sort(ev.begin(),ev.end(),bysnp);
    vector<uint64_t> fg((size_t)M*W,0);
    { size_t e=0;
      for(long s=0;s<M;s++){
        while(e<ev.size()&&ev[e].snp==s){ cur[ev[e].hap]=ev[e].src; e++; }
        const uint64_t* a=&anc[s*AW]; uint64_t* g=&fg[s*W];
        for(long h=0;h<nfh;h++){ uint32_t k=cur[h]; g[h>>6]|=((a[k>>6]>>(k&63))&1ULL)<<(h&63); }
      } }
    vector<uint64_t>().swap(anc); ev.clear();

    // meioses: progeny haplotype 2i = paternal, 2i+1 = maternal
    vector<uint32_t> pc(nph);
    std::poisson_distribution<int> nx(CHRLEN[c]*1e-8);
    for(long h=0;h<nph;h++){
      uint32_t parent=(h&1)?dam[h/2]:sire[h/2]; int side=r()&1; pc[h]=2*parent+side;
      int n=nx(r); vector<double> x(n); for(double&v:x) v=U(r)*CHRLEN[c]; std::sort(x.begin(),x.end());
      for(double v:x){ side^=1; uint32_t s=snp_at(v); if(s<M) ev.push_back({s,(uint32_t)h,2*parent+side}); }
    }
    std::stable_sort(ev.begin(),ev.end(),bysnp);

    // format and compress blocks of SNPs in parallel, write in order
    const long BL=64, batch=threads*2; size_t e=0;
    for(long b0=0;b0<M;b0+=BL*batch){
      long nb=std::min(batch,(M-b0+BL-1)/BL);
      vector<vector<uint32_t>> state(nb); vector<size_t> e0(nb);
      for(long b=0;b<nb;b++){
        long end=std::min(M,b0+(b+1)*BL); state[b]=pc; e0[b]=e;
        while(e<ev.size()&&(long)ev[e].snp<end){ pc[ev[e].hap]=ev[e].src; e++; }
      }
      vector<string> zf(nb), zp(nb);
      #pragma omp parallel for schedule(dynamic,1)
      for(long b=0;b<nb;b++){
        long s0=b0+b*BL, end=std::min(M,s0+BL); size_t k=e0[b]; vector<uint32_t>& st=state[b];
        string tf, tp; tf.reserve((end-s0)*(4*nfound+64)); tp.reserve((end-s0)*(4*nprog+64));
        for(long s=s0;s<end;s++){
          while(k<ev.size()&&(long)ev[k].snp==s){ st[ev[k].hap]=ev[k].src; k++; }
          const uint64_t* g=&fg[s*W]; char head[128];
          int hl=snprintf(head,sizeof head,"%d\t%d\t%d_%d\t%c\t%c\t.\tPASS\t.\tGT",c+1,pos[s],c+1,pos[s],ref[s],alt[s]);
          auto bit=[&](uint32_t h){ return char('0'+((g[h>>6]>>(h&63))&1)); };
          auto line=[&](string& t,long n,const uint32_t* src){
            t.append(head,hl); size_t o=t.size(); t.resize(o+4*n+1); char* q=&t[o];
            for(long i=0;i<n;i++,q+=4){ q[0]='\t'; q[1]=bit(src?src[2*i]:2*i); q[2]='|'; q[3]=bit(src?src[2*i+1]:2*i+1); }
            *q='\n';
          };
          line(tf,nfound,nullptr); line(tp,nprog,st.data());
        }
        bgzf(tf.data(),tf.size(),zf[b],level); bgzf(tp.data(),tp.size(),zp[b],level);
      }
      for(long b=0;b<nb;b++){ put(ff,zf[b]); put(fp,zp[b]); }
    }
    fprintf(stderr,"chr%-2d %8ld SNPs done  (%.0f s)\n",c+1,M,omp_get_wtime()-t0);
  }
  static const unsigned char EOFB[28]={31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,27,0,3,0,0,0,0,0,0,0,0,0};
  for(FILE* f:{ff,fp}){ if(fwrite(EOFB,1,28,f)!=28 || fclose(f)) die("write failed"); }
  return 0;
}
