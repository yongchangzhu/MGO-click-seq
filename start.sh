#!/bin/bash

nohup bash -l -c "bash main.sh main.snakefile" > main.log 2>&1 &

