#include <numbers>
#include <iostream>
#include <cmath>
#include <vector>

#include <TGraph.h>
#include <TCanvas.h>
#include <TFile.h>


double pi = std::numbers::pi;
double twopi = 2*pi;


double wrap_phi(double phi) {

    double r = fmod(phi, twopi);
    return (r < 0) ? r + twopi : r;

  }

double delta_phi(double inphi1, double inphi2){

  double phi1 = wrap_phi(inphi1);
  double phi2 = wrap_phi(inphi2);

  double dphi = phi1 - phi2;
  
  if (dphi < pi) {
    dphi = std::fabs(dphi + twopi);
} else if (dphi > pi) {
    dphi = std::fabs(dphi - twopi);
} else {
    dphi = std::fabs(dphi);
}

  return dphi;

}



