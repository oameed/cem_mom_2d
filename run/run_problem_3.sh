#! /bin/bash

source activate scppy

cd     run

python mom_2d.py -p 'problem_3' -v '03' -n 15
