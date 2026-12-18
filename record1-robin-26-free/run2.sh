#!/bin/bash
cd /home/user/robin
C=$((1<<42))
for i in $(seq 0 31); do
  f=chunk_$(printf %02d $i).bin
  [ -f $f ] && continue
  A=$((i*C)); B=$(((i+1)*C))
  s=$(date +%s); ./scan $A $B 24 4 $f.tmp && mv $f.tmp $f; echo "$i done $(( $(date +%s)-s ))s" >> run.log
done
echo ALLDONE32 >> run.log
