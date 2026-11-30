#!/usr/bin/env bash
set -e

date_id=${1:-20261111}
mkdir -p "./data_out/Cali_${date_id}/figures"
./bin/CalRatio_Cali "$date_id"
