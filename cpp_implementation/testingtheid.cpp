#include "maples.h"
#include <vector>
#include <iostream>
#include <ostream>
#include <cmath>


int main(){

  std::vector<double> xv;

  xv.push_back(0.22);

  std::vector<double> yv;

  yv.push_back(0.44);

/*
  std::vector<double> zv = xv + yv;

  for (float zi: zv){

    std::cout << zi << std::endl;


    };
*/

  for (double xelem: xv){
    std::cout << "x has: " << xelem << std::endl;

    };


  for (double yelem: yv){
    std::cout << "y has: " <<yelem << std::endl;
    
  };


  std::vector<double> oldxv;
  oldxv = xv;

  std::vector<double> zv;
  xv.insert(xv.end(), yv.begin(), yv.end());

  zv = xv;
  xv = oldxv;


  for (double zelem: zv){

  std::cout << "z has: " << zelem << std::endl;

  };

  
  double znum = std::hypot(1.0,2.0,3.0);

  std::cout << znum << std::endl;


  return 0;
};


