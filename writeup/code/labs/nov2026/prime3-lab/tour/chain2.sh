#!/bin/bash
part=$1
until grep -q "^done" big3_a_${part}.err 2>/dev/null; do sleep 5; done
./bigrun3.sh $part b 23 25 27
./bigrun4.sh $part a 29 31 37 41
./bigrun4.sh $part c 5 7 11 13
./bigrun4.sh $part d 43
