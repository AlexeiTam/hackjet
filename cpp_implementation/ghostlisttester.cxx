#include "naive.h"


int main() {

  std::vector<int> idlist;
  idlist.push_back(1);


  MJet j1(10,1,2,3,idlist);


  std::vector<int> testerghosts;
  testerghosts.push_back(42);


  j1.ghost_list = testerghosts;

  for (int gj: j1.ghost_list) {

    std::cout << gj << std::endl;

  }
  

  return 0;





}



