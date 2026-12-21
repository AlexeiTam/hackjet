#include "naive.h"




int main() {

  std::vector<int> idlist;

  idlist.push_back(1);

  MJet j1(10,1,2,3,idlist);

  std::cout << "pT^2 should be 5 and it is: " << std::pow(j1.pT(),2) << std::endl;
  std::cout << "p^2 should be 14 and it is: " << std::pow(j1.p(),2) << std::endl;

  std::cout << "m^2 should be 86 and it is: " << std::pow(j1.m(),2) << std::endl;


  MJet j2(21.0,0.0,0.0,12.0, idlist);
  MJet j3(12,1.0,2.0,0.0, idlist);

  double j2eta = j2.eta();
  double j3eta = j3.eta();
  double j1eta = j1.eta();


  //testing if vector comparison works the way I expect...

  std::vector<int> v1 = {1};
  std::vector<int> v2 = {1};


  std::cout << "here we see: " << (v1 == v2) << std::endl;

  std::cout << j1 << std::endl;
  std::cout << "btw," << std::min(1.22,5.6) << std::endl;


  std::vector<int> v3 = {1,4,5,7};


  int* v3list = v3.data();

  for (int i = 0; i < v3.size(); i++){ std::cout << v3list[i] << std::endl; }

  std::cout << "##################" << std::endl;

  std::cout << d_ij(-1,j1,j3,0.4) << std::endl;

  std::cout << "##################" << std::endl;


  std::vector<MJet> lastjets;

  lastjets.push_back(j1);
  lastjets.push_back(j2);
  lastjets.push_back(j3);

  for (MJet jet : lastjets) { std::cout << jet << std::endl;}

  std::cout << "##############################" << std::endl;

  std::vector<int> numpties = {10123,1233321,22222,4444,909023,7767};

  std::erase_if(numpties, [](int x) {return x % 2 == 0;});

  for (int numptie_elem: numpties) { std::cout << numptie_elem << std::endl; }
  
  std::vector<ClustHistoryStep> histstepvec = {};
  
  ClustHistoryStep histstep1 = {"isolate", {1,5,912,45}, {}};
  ClustHistoryStep histstep2 = {"merge", {20,55,9}, {23,78,89}};

  histstepvec.push_back(histstep1);
  histstepvec.push_back(histstep2);

  for (ClustHistoryStep c : histstepvec) { 

    std::cout << "############" << std::endl;
    std::cout << c.action << std::endl;

    std::cout << "a_ids:" << std::endl;
    for (int a_elem : c.ids_a ) { std::cout << a_elem << " ";} 

    std::cout << "\n";

    std::cout << "b_ids:" << std::endl;
    for (int b_elem : c.ids_b ) { std::cout << b_elem << " ";}

    std::cout << "\n";
  
  }
  
  std::vector<MJet> ghostedjetpack;
  ghostedjetpack = GhostJetPopulator(lastjets, -10.0, 10.0, 10, -5.0, 5.0, 5);  
  
    
}


