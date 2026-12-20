# PyBLUP
Mixed models for quantitative genetics and breeding in Python


## Download simulated data
```bash
curl -s https://api.figshare.com/v2/articles/35443075 | grep -o 'https://ndownloader.figshare.com/files/[0-9]*' | xargs -n 1 wget --content-disposition
wc -l progeny.{bim,fam}
```
Output
```
  700000 progeny.bim
   30000 progeny.fam
```
