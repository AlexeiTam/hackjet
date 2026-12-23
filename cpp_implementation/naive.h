#include <numbers>
#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>

#include "TGraph.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TTree.h"
#include "TBranch.h"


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
      
      ClustHistoryStep step = {"isolate", active[indices_min[0]].id, {}};
      clustering_history.push_back(step);

      std::swap(active[indices_min[0]], active[active.size()-1]);
      active.pop_back();
          
  
    } else if (type_min == "pairwise") {
      //merge jets; remove merged jets and return result to active pool
      
      MJet new_jet = active[indices_min[0]] + active[indices_min[1]];

      ClustHistoryStep step = {"merge", active[indices_min[0]].id, active[indices_min[1]].id};
      clustering_history.push_back(step);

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

std::vector<MJet> GhostJetPopulator(std::vector<MJet> jet_input, double y_min, double y_max, int ny, double phi_min, double phi_max, int nphi, double epsil = 1e-6, int version=1) {
    /*

    Populates a set of input jets with ghosts jets. In particular, takes jet_input set,
  and adds a series of ny*nphi many ghost jets in a uniform (y,phi) grid.

  Parameters:
      jet_input (std::vector<MJet>): List of input jets.
      y_min, y_max (double): rapidity (y) bounds of the uniform (y,phi) grid where ghost jets are populated.
      phi_min, phi_max (double): phi-bounds of the uniform (y,phi) grid where ghost jets are populated.
      ny, nphi (int): number of ghost jets populated along y,phi axis respectively, resulting in N = ny*nphi many ghost jets.

      epsil (double): Energy of ghost jet, by default a soft, massless jet, with E = |p|= epsil.

      version (-1 or 1): alternating between versions of ghost jet indexing.

  Returns:
      list: List of input jets with added ghost jets.
    

    */

    std::vector<std::vector<double>> y_phi_coordinates;

    double y_axis[ny];
    double phi_axis[nphi];

    for (int i = 0; i < ny; i++) { y_axis[i] = y_min + (i)*((y_max - y_min)/(ny-1)); }
    for (int i = 0; i < nphi; i++) {phi_axis[i] = phi_min + (i)*((phi_max - phi_min)/(nphi-1)); }

    
    for (double phi_elem : phi_axis) {

      for (double y_elem : y_axis) {

        y_phi_coordinates.push_back({y_elem, phi_elem});

      }

    }    


    double pz_ghost, pT_ghost, px_ghost, py_ghost;
    std::vector<MJet> gj_set = jet_input;

    std::vector<int> gjcount = {0};

    for (std::vector<double> y_phi_element : y_phi_coordinates) {

      /*

      to obtain 4-momenta components from energy E and y,phi coordinates:

      pz = E*tanh(y)
      pT = sqrt(E^2 - pz^2)
      px = pT*cos(phi)
      py = pT*sin(phi)
      
      note: y = y_phi_element[0]; phi = y_phi_element[1]
      */
      
      gjcount[0] += 1;

      pz_ghost = epsil*( std::tanh(y_phi_element[0]) );
      pT_ghost = std::sqrt(epsil*epsil - pz_ghost*pz_ghost);
      px_ghost = pT_ghost*( std::cos(y_phi_element[1]) );
      py_ghost = pT_ghost*( std::sin(y_phi_element[1]) );

      if (version == 1) {
        gjcount[0] += (jet_input.size() - 1);
      } else if (version == -1) {
        gjcount[0] = (-1)*gjcount[0];
      } else {
        throw std::invalid_argument("Invalid value for version parameter.");
      }

      gj_set.push_back(MJet(epsil, px_ghost, py_ghost, pz_ghost, gjcount));
      
    }
        

    return gj_set; 
}



////////// SIFT //////////


/*

NOTE TO SELF:

function checklist:

d_ij_SIFT(j1, j2) -- pairwise distance
epsil_param(jet1, jet2) -- to determine whether to cluster, drop, isolate
SIFT(j_initial, thresholding=False, pT_threshold=0.0, eta_threshold=0.0)
  --the actual clustering function

*/

double d_ij_SIFT(MJet j1, MJet j2) {

  return ( 2*(((j1.E)*(j2.E)) - ((j1.px)*(j2.px)) - ((j1.py)*(j2.py)) - ((j1.pz)*(j2.pz))) )/(( ((j1.E)*(j1.E)) - ((j1.pz)*(j1.pz)) ) + ( ((j2.E)*(j2.E)) - ((j2.pz)*(j2.pz))));

}


int epsil_param(MJet j1, MJet j2) {

  int out_epsil;
  double E_T_A, E_T_B;

  E_T_A = std::sqrt( ((j1.pT())*(j1.pT())) + ((j1.m())*(j1.m())));
  E_T_B = std::sqrt( ((j2.pT())*(j2.pT())) + ((j2.m())*(j2.m())));

  double dist = d_ij_SIFT(j1, j2);

  out_epsil = ( E_T_A*E_T_B )/((E_T_A*E_T_A) + (E_T_B*E_T_B));
  out_epsil = (2.0*out_epsil)*(2.0*out_epsil);

  if ( dist >= 1){
    
    return 2;

  } else if ( dist > out_epsil){

    return 1;

  } else {

    return 0;
  
  }
 

}



void SIFT(std::vector<MJet> j_initial, std::vector<MJet>& final_jets, std::vector<ClustHistoryStep>& clustering_history, bool thresholding=false, double pT_threshold = 0.0, double eta_threshold = 0.00) {


  std::vector<MJet> active = j_initial;
  
  while (active.size() > 0) {

    //setup
    double d_min = std::numeric_limits<double>::infinity();
  
    int indices_min[2];

    indices_min[0] = -1;
    indices_min[1] = -1;
  
    double dij;


    //double-loop over all possible active jet pairs

    for (int i = 0; i < active.size(); i++){

      for (int j = i+1; j < active.size(); j++){

        dij = d_ij_SIFT(active[i], active[j]);

        if (dij < d_min){
          d_min = dij;
          indices_min[0] = i;
          indices_min[1] = j;
        }        


      } //end of j-loop
    
    } //end of i-loop

    int idx1 = indices_min[0];
    int idx2 = indices_min[1];
    if (idx1 < idx2){
      int tmp_idx = idx1;
      idx1 = idx2;
      idx2 = tmp_idx;
    } //likely unnecessary, but can't be too careful
    
    MJet j_1 = active[idx1];
    MJet j_2 = active[idx2];

    bool cdi_condition = epsil_param(active[idx1], active[idx2]); //to determine whether to cluster, drop, or isolate (cdi)

    ClustHistoryStep step;
    
    if (cdi_condition == 2){
      //ISOLATE: promote the two selected jets to final state, and remove them from 'active' pool
      final_jets.push_back(j_1);
      final_jets.push_back(j_2);
    
      std::swap(active[idx2], active[active.size() - 1]);
      active.pop_back();      
      std::swap(active[idx1], active[active.size() - 1]); 
      active.pop_back();
    
      step = {"isolate", j_1.id, j_2.id};
      clustering_history.push_back(step);
      

    } else if (cdi_condition == 1){
      //DROP: drop softer jet in pair (by E_T), keep harder jet in the 'active' pool
      
      ET1 = ((j_1.E)*(j_1.E)) - ((j_1.pz)*(j_1.pz));
      ET2 = ((j_2.E)*(j_2.E)) - ((j_2.pz)*(j_2.pz));
      
      if (ET1 >= ET2){  
        std::swap(active[idx2], active[active.size() - 1]);
        active.pop_back();
        step = {"drop", j_2.id, {}};
        clustering_history.push_back(step);
        
      } else {
        std::swap(active[idx1], active[active.size() - 1]);
        active.pop_back();

        step = {"drop", j_1.id, {}};
        clustering_history.push_back(step);
      }
    
    } else {
      //CLUSTER: combine j_1 and j_2 to form j_3; remove j_1 and j_2 from active pool and add j_3 to the 'active'
      
      std::swap(active[idx2], active[active.size() - 1]);
      active.pop_back();      
      std::swap(active[idx1], active[active.size() - 1]);  
      active.pop_back();   

      active.push_back(j_1+j_2);

      step = {"merge", j_1.id, j_2.id};
      clustering_history.push_back(step);   
      
    
    }

  } //end of active loop

  if (thresholding){
    std::erase_if( final_jets , [pT_threshold](MJet finjet){ return finjet.pT() < pT_threshold ; }); //removing all final-state jets with insufficient pT
    std::erase_if( final_jets , [eta_threshold](MJet finjet){ return std::abs(finjet.eta()) > eta_threshold ;}); //removing all final-state jets too forward in beam
  }


} //end of SIFT function



////////// I/O //////////


/*

NOTE TO SELF: need to read/write TTrees with:

"E", "px", "py", "pz", "id", "pT", "eta", "phi"


*/

std::vector<MJet> JetReader(TString filename){

  //obtain TFile
  std::unique_ptr<TFile> f(TFile::Open(filename));
  if (!f || f->IsZombie()) {  return {}; }

  TTree* tree = (TTree*)f->Get("pdEventTree");
  double E, px, py, pz, pT, eta, phi;
  std::vector<int> id;

  tree->SetBranchAddress("E", &E);
  tree->SetBranchAddress("px", &px);
  tree->SetBranchAddress("py", &py);
  tree->SetBranchAddress("pz", &pz);
  tree->SetBranchAddress("id", &id);
  tree->SetBranchAddress("pT", &pT);
  tree->SetBranchAddress("eta", &eta);
  tree->SetBranchAddress("phi", &phi);


  //begin constructing MJets to return, by iterating over each TTree row
  std::vector<MJet> outputvec;
  for ( Long64_t i = 0; i < tree->GetEntries(); i++) {
    tree->GetEntry(i);
    outputvec.emplace_back(MJet(E,px,py,pz,id));

  }

  return outputvec;

}


  void JetWriter(TString filename, TString treename, std::vector<MJet> written_jets) {

  
    std::unique_ptr<TFile> TreeFile( TFile::Open(filename) );
    TTree* tree = new TTree("tree", treename);

    double E_in, px_in, py_in, pz_in, pT_in, eta_in, phi_in;
    std::vector<int> id_in;

    tree->Branch("E", &E_in);
    tree->Branch("px", &px_in);
    tree->Branch("py", &py_in);
    tree->Branch("pz", &pz_in);
    tree->Branch("id", &id_in);
    tree->Branch("pT", &pT_in);
    tree->Branch("eta", &eta_in);
    tree->Branch("phi", &phi_in);

    for (MJet wjet : written_jets) {

      E_in = wjet.E;
      px_in = wjet.px;
      py_in = wjet.py;
      pz_in = wjet.pz;
      id_in = wjet.id;

      pT_in = wjet.pT();
      eta_in = wjet.eta();
      phi_in = wjet.phi();
      tree->Write();

    }
    
    TreeFile->Close();

    

  }










