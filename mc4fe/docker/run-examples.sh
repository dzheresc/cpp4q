#!/bin/sh
# Run every chapter example in order.
set -e
for e in ch01_foundations ch02_random_numbers ch03_sample_paths ch04_variance_reduction ch05_quasi_monte_carlo \
         ch06_discretization ch07_greeks ch08_american ch09_risk; do
  echo "================================================================ $e"
  "mc4fe_$e"
  echo
done
