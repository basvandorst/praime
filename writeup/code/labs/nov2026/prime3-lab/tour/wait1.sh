#!/bin/bash
for i in $(seq 1 60); do if [ -s psp2_1e10.log ]; then break; fi; sleep 10; done; cat psp2_1e10.log
