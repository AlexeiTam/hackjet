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


int main(){

//  double pi = std::numbers::pi;
//  double twopi = 2*pi;

  std::cout << pi << std::endl;
  std::cout << twopi << std::endl;

  double testin = 9.42;

  std::cout << "testing wrap_phi(9.42)" << wrap_phi(testin) << std::endl;

  std::vector<double> x;
  std::vector<double> y;

  int N = 1000;
  float dphi = 20.0/1000;

  for (int i=0; i < N; i++) {

    x.push_back(i*dphi);
    y.push_back(wrap_phi(i*dphi));

}



  TGraph *gr = new TGraph(N,x.data(),y.data());
  TCanvas *c1 = new TCanvas("c1", "Simple Graph", 800, 600);

    // Draw with options: Axis, Continuous Line, Point Markers
    gr->Draw("AC*");
    
    // Save as image
    c1->SaveAs("graph.png");


  return 0;
};

