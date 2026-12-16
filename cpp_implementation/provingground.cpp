#include <iostream>
#include "maples.h"



int main(){

  std::cout << "Hello world!" << std::endl;
  int x = 4;
  int y = 7;

  int z;
  z = add(x,y);

  std::cout << "z is:" << z << std::endl;

  
  Heffalump Lumpy;

  Lumpy.check_in_on_heffalump();

  return 0;

}
