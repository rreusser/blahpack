#!/bin/bash
cd "$(dirname "$0")"
./dsymm/timing.sh timing.txt
./zhemm/timing.sh timing.txt
