#!/bin/bash

multiqc . \
  -m fastqc \
  -o ../multiqc_mammary_female \
  -n LV41_LV78_multiqc.html