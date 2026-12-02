#!/bin/bash

kb count -x BULK -o ../kallisto_mammary_boot -i ../kb_indices/mm39/index.idx -g ../kb_indices/mm39/t2g.txt --parity=paired --strand=unstranded --tcc --matrix-to-directories -t 10 --bootstraps 100 ../batch_mammary.txt