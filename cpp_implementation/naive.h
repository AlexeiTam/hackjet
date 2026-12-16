#include <numbers>
#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>

#include <TGraph.h>
#include <TCanvas.h>
#include <TFile.h>


////////// Phi-wrapping //////////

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
  
  if (dphi < -1.0*pi) {
    dphi = std::fabs(dphi + twopi);
} else if (dphi > pi) {
    dphi = std::fabs(dphi - twopi);
} else {
    dphi = std::fabs(dphi);
}

  return dphi;

}


////////// protojet class (MJet) ////////


class MJet{
  public:
    double E;   //first defining attributes
    double px;
    double py;
    double pz;
    std::vector<int> id;
    std::vector<int> ghost_list;    //need to include ghost_list; list of (y,phi) coordinates of included ghost jets //for now, it'll just sit empty
    

    //constructor

    MJet(double E_in, double px_in, double py_in, double pz_in, std::vector<int> id_in){
      E = E_in;
      px = px_in;
      py = py_in;
      pz = pz_in;
      id = id_in;
    };

    //secondary derived attributes
    double pT() { return std::hypot(px, py); }
    double p() { return std::hypot(px, py, pz);}
    double m() {
      double m2 = std::max(0.0, E*E - p()*p());
      return std::sqrt(m2);
      }   //std::sqrt one we get <cmath> in

    double phi() {
      return wrap_phi(std::atan2(py,px));
    }

    double eta() {
      //pseudorapidity
      
      if (pT() == 0 && pz == 0) {
        std::cout << "no momentum: just reverting value to zero." << std::endl;
        return 0;
      } else if (pT() == 0.0) {
        return (pz >= 0) ? 1e5 : -1e5; //fix to ensure proper accounting for sign-aware beam convention
      } else if (pz == 0.0) {
        return 0;        
      } else {
        return -std::log(std::tan(theta()/2));
      }

      }
    
    double theta() {
      //azimuthal angle

      /* Old version, carryover from Python version that does not work properly here
      if (pT() == 0 && pz == 0) {
        std::cout << "no momentum: just reverting value to zero." << std::endl;
        return 0;
      } else if (pT() == 0.0) {
        return 0;
      } else if (pz == 0.0) {
        return pi;
      } else {
        double theta_result = (std::atan2(pT(),pz));
        if (theta_result <= 0) {theta_result += pi;}
        return theta_result;
        
      }
      */

      return std::atan2(pT(), pz);
      

      }

    double y() {
      //rapidity

      if (E + pz == 0) {
          return -1e5;
    
      } else if (E - pz == 0) {
          return 1e5;

      } else {
        return (0.5)*(std::log( (E+pz)/(E-pz) ));

      }


      }
    
    
    //magic methods
    
    MJet operator+(MJet other){
      //need to fix id concatenation; just set combination
      //combination = id; combination.insert(...)
      //return MJet(..., combination)
      std::vector<int> combination = id;
      combination.insert(combination.end(), other.id.begin(), other.id.end());
      return MJet(E+other.E, px+other.px, py+other.py, pz+other.pz, combination);
    }


    bool operator==(MJet other) {

      return (E == other.E) && (px == other.px) && (py == other.py) && (pz == other.pz); 

    }

    //extract constituent amount, and list

    
    int* extract_constituents(){
      //reads <id> attribute of MJet, then returns an <int? array of length id.size() with the jet constituents
      return id.data();
      }
   


    
    
};
////////// end of MJet Class //////////



std::ostream& operator<<(std::ostream& out, const MJet& j){
    //overloading print operator for MJet: initially 
    out << "4-momentum: {" << j.E << "," << j.px << "," << j.py << "," << j.pz << "}";

    return out;
    }




////////// pairwise distances and clustering //////////



double d_ij(int mode, MJet j1, MJet j2, double R_0, double epsilon=1e-6) {
    /*  
    calculates and returns the pairwise distance between two protojet MJet objects (from kt-family of algorithms)

    int mode  -- (1: kT)
              -- (0: Cambridge-Aachen)
              -- (-1: anti-kT)

    MJet j1, j2 -- the pair of protojets (MJet objects) whose pairwise distance is being calculated

    double epsilon  -- small parameter to avoid division by zero;
                    -- defaults to 10^-6
    
    returns: double d_ij -- pairwise distance: min(pT_1^2*mode, pT_2^2*mode)* (dR^2)/R_0^2;
                            with dR^2 = (y1-y2)^2 + (phi1-phi2)^2
    */


  double pT1_sq = std::pow( j1.pT(), 2.0*mode);
  double pT2_sq = std::pow( j2.pT(), 2.0*mode);

  double min_pT_sq = std::min(pT1_sq, pT2_sq);

  double delta_R_sq = std::pow( (j1.y() - j2.y()), 2) + std::pow( delta_phi(j1.phi(), j2.phi()), 2);

  double output = (min_pT_sq)*(delta_R_sq / (R_0*R_0));

  return output;

}


double d_iB(int mode, MJet j){
/*

  returns beam distance as calculated for kT-family of algorithms;
  
    int mode  -- (1: kT)
              -- (0: Cambridge-Aachen)
              -- (-1: anti-kT)

    MJet j -- the protojet whose "beam distance" is being calculated

*/

  return std::pow(j.pT(), 2*mode);


}


//a bundle to put into clustering_history vectors to track steps throughout clustering history
struct ClustHistoryStep{
  std::string action;
  std::vector<int> ids_a;
  std::vector<int> ids_b;

};

void gen_clustering(int mode, std::vector<MJet> j_initial, double R_0, std::vector<MJet>& final_jets, std::vector<ClustHistoryStep>& clustering_history,bool thresholding=false, double pT_threshold=0.0, double eta_threshold=0.0) {

  /*

//////////////////////////  NOTES TO SELF: ////////////////////////

need to include <clustering_history> and <final_jets> as empty args,
function will modify them instead of returning them

also discuss more about params and what the function does in docstring

!! j_initial needs to be a vector now.  And we don't want to alter j_initial itself; best to copy and 
use the copy as the "active pool". 

/////////////////////////////////////////////////////////////////
  */



  std::vector<MJet> active = j_initial; //initializing active pool

  while (active.size() > 0) {
    
    double d_min = std::numeric_limits<double>::infinity(); //initializing minimum distance as infinity

    //indices_min, type_min trackers initially set to garbage values to check in case
    //no clustering has occured or as way to flag 

    int indices_min[2]; //array that holds the indices of jets to be considered 
                        //for clustering or promotion to final state
    indices_min[0] = -1;
    indices_min[1] = -1;

    std::string type_min = "None";   //string to determine if jets will be merged or promoted to final state
    
    double dij, diB; 
    

    //initial loop through beam distances

    for (int i = 0; i < active.size(); i++){

      diB = d_iB(mode, active[i]);

      if (diB < d_min) {

        d_min = diB;
        indices_min[0] = i;
        type_min = "beam";

      }

    
    }


    //main loop through all pairwise distances 


    for (int i = 0; i < active.size(); i++){

      for (int j = i+1; j < active.size(); j++){

        dij = d_ij(mode, active[i], active[j], R_0);
        
        if (dij < d_min) {

          d_min = dij;
          indices_min[0] = i;
          indices_min[1] = j;
          type_min = "pairwise";

        }

      }

    }

    //cluster/promote, now that distance matrix is filled out

    if (type_min == "beam") {
      //promote to final state: remove promoted jet from active pool

      final_jets.push_back(active[indices_min[0]]);
      
      std::swap(active[indices_min[0]], active[active.size()-1]);
      active.pop_back();
          
  
    } else if (type_min == "pairwise") {
      //merge jets; remove merged jets and return result to active pool
      
      MJet new_jet = active[indices_min[0]] + active[indices_min[1]];

      std::swap(active[indices_min[1]], active[active.size() - 1]);
      active.pop_back();
      std::swap(active[indices_min[0]], active[active.size() - 1]);
      active.pop_back();

      active.push_back(new_jet);


    } else {
      //no valid clustering/final state candidate

      throw std::invalid_argument("Invalid type_min value: No valid clustering or beam distance found.");


    }


    //apply thresholding after clustering is complete





}

if (thresholding) {

      std::erase_if( final_jets , [pT_threshold](MJet finjet){ return finjet.pT() < pT_threshold ; }); //removing all final-state jets with insufficient pT
      std::erase_if( final_jets , [eta_threshold](MJet finjet){ return std::abs(finjet.eta()) > eta_threshold ;}); //removing all final-state jets too forward in beam

}

}




//Ghost Jets

//GhostJetPopulator
















