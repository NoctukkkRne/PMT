#include "Function.h"

#include <cmath>

static const double pi = 3.1415927;

double Gaus(double val, double *par) {
  const double x = val;
  const double A = par[0];
  const double mu = par[1];
  const double sigma = par[2];

  double y1 = A / sqrt(2.0 * pi * pow(sigma, 2));
  double y2 = exp(-pow(x - mu, 2) / (2.0 * pow(sigma, 2)));

  return y1 * y2;
}

double Expo(double val, double *par) {
  const double x = val;
  if (x < 0.0) {
    return 0.0;
  }
  const double A = par[0];
  const double tau = par[1];

  return A / tau * exp(-x / tau);
}

double Heaviside(double val, double *par) {
  const double x = val;
  if (x < 0.0) {
    return 0.0;
  }
  const double A = par[0];

  return A;
}
