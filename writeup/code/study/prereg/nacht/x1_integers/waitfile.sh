#!/bin/bash
for i in $(seq 1 380); do
  if [ -s "$1" ] && grep -q w1_se "$1"; then exit 0; fi
  sleep 3
done
