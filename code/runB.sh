#!/bin/bash
# run program B for n with 4 parallel parts (gentreeg res/mod), then combine
n=$1; P=${2:-4}
for r in $(seq 0 $((P-1))); do ./b993 -q $n $r/$P > runs/b_${n}_$r.nlc 2> runs/b_${n}_$r.err & done
wait
python3 - $n $P <<'PY'
import sys,re
n,P=map(int,sys.argv[1:])
cnt=nu=nl=hs=si=0; ah={}
for r in range(P):
    t=open(f'runs/b_{n}_{r}.err').read()
    m=re.search(r'B trees (\d+) nonunimodal (\d+) nonlogconcave (\d+) hashsum ([0-9a-f]+) sumI1 (\d+)',t)
    a,b,c,d,e=m.groups(); cnt+=int(a); nu+=int(b); nl+=int(c); hs=(hs+int(d,16))%2**64; si+=int(e)
    for k,v in re.findall(r' (\d+):(\d+)',t.split('alpha_hist')[1]): ah[int(k)]=ah.get(int(k),0)+int(v)
print(f"B n {n} trees {cnt} nonunimodal {nu} nonlogconcave {nl} hashsum {hs:016x} sumI1 {si}")
print("alpha_hist"+''.join(f" {k}:{ah[k]}" for k in sorted(ah)))
PY
