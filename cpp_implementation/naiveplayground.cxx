#include "naive.h"



int main(){



//  double x = pi/2;
//  std::cout << x << std::endl;


/*

NOTE TO SELF: 

pi, twopi and other variables declared and defined in "naive.h" 
can now just be used; don't need a <naive::pi> (in fact, can't use it that way), just use <pi>


*/

std::vector<int> idtest;
idtest.push_back(1);

MJet protojet(10.0,1.0,2.0,3.0,idtest);


std::cout << "transverse momentum: " << protojet.pT << std::endl;
std::cout << "momentum: " << protojet.p << std::endl;


  return 0;
}


