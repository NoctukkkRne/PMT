#!/usr/bin/env bash
set -e

date_id=${1:-20261111}
mkdir -p "./data_out/Meas_${date_id}/figures"
./bin/CalRatio_Meas "$date_id"
