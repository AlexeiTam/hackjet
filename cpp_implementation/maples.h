#include <cmath>
#include <iostream>




int add(int a, int b){
  int output;
  output = a+b;
  return output;
};



class Heffalump{
  public:
    float lumpiness;
    int age;
    bool happy;
    void check_in_on_heffalump(std::string thoughts="...so yeah"){std::cout << inner_thoughts << thoughts << std::endl;};



  private:
    std::string inner_thoughts = "i like apples";

};



/*

* need to figure out functions; may need to use <inline> for functions, 
  constexpr for constants


*/


class MJet{
  public:
    double E;   //first defining attributes
    double px;
    double py;
    double pz;
    double id;  

    //constructor

    MJet(double E_in, double px_in, double py_in, double pz_in, double id_in){  
      E = E_in;
      px = px_in;
      py = py_in;
      pz = pz_in;
      id = id_in;  
    };
  

    double pT = std::hypot(px, py);
    double p = std::hypot(px, py, pz);

    


};









