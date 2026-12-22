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

int main() {
TString filename = "treetestfile.root";

std::unique_ptr<TFile> TreeFile(TFile::Open(filename, "RECREATE"));

return 0;
}



