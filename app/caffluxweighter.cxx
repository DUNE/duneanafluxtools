#include "duneanafluxtools/CAFInterface.h"
#include "duneanafluxtools/FluxWeighter.h"

#include "duneanaobj/StandardRecord/SRGlobal.h"
#include "duneanaobj/StandardRecord/StandardRecord.h"
#include "duneanaobj/StandardRecord/Flat/FlatRecord.h"

#include "TFile.h"
#include "TTree.h"

#include "Compression.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// #define DAFT_VERBOSE

int main(int argc, char const *argv[]) {

  auto usage = [&]() {
    std::cout
        << "RUNLIKE: " << argv[0]
        << " [--nd|--fd] [--fhc|--rhc] input_caf.root output_caf.root\n"
           "  --nd / --fd   : force near/far detector tables. Default: "
           "infer from mc.nu.baseline (< 1000 m => ND).\n"
           "  --fhc / --rhc : force neutrino/antineutrino-mode tables. "
           "Default: infer from beam.hornI (> 0 => FHC).\n"
           "  Use the overrides when baseline/hornI are not filled in the "
           "input CAF (e.g. baseline = NaN, hornI = 0), otherwise events "
           "silently get FD and/or RHC weights."
        << std::endl;
  };

  int force_nd = -1;     // -1: infer, 0: FD, 1: ND
  int force_numode = -1; // -1: infer, 0: RHC, 1: FHC
  std::vector<std::string> positional;
  for (int ai = 1; ai < argc; ++ai) {
    std::string arg(argv[ai]);
    if (arg == "--nd") {
      force_nd = 1;
    } else if (arg == "--fd") {
      force_nd = 0;
    } else if (arg == "--fhc") {
      force_numode = 1;
    } else if (arg == "--rhc") {
      force_numode = 0;
    } else if ((arg == "-h") || (arg == "--help") || (arg == "-?")) {
      usage();
      return 0;
    } else if (!arg.empty() && arg[0] == '-') {
      std::cout << "[ERROR]: Unknown option " << arg << std::endl;
      usage();
      return 1;
    } else {
      positional.push_back(arg);
    }
  }

  if (positional.size() != 2) {
    usage();
    return 1;
  }
  std::string const input_name = positional[0];
  std::string const output_name = positional[1];

  std::cout << "Detector tables: "
            << (force_nd == -1 ? "inferred from mc.nu.baseline"
                               : (force_nd ? "forced ND" : "forced FD"))
            << "; beam mode: "
            << (force_numode == -1 ? "inferred from beam.hornI"
                                   : (force_numode ? "forced FHC"
                                                   : "forced RHC"))
            << std::endl;

  TFile *fin = TFile::Open(input_name.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cout << "[ERROR]: Failed to open " << input_name
              << " for reading." << std::endl;
    return 1;
  }

  bool cafmakerdir = false;
  auto caf = fin->Get<TTree>("cafTree");
  if (!caf) {
    caf = fin->Get<TTree>("cafmaker/cafTree");
    cafmakerdir = true;
  }
  if (!caf) {
    std::cout << "[ERROR]: Failed to read cafTree or cafmaker/cafTree from "
              << input_name << "." << std::endl;
    return 1;
  }

  caf::StandardRecord *SR = nullptr;
  caf->SetBranchAddress("rec", &SR);
  Long64_t ents = caf->GetEntries();
  std::cout << "Input cafTree has " << ents << " entries." << std::endl;

  // **** create hierarchical CAF ****

  TFile *fout = TFile::Open(output_name.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cout << "[ERROR]: Failed to create " << output_name << std::endl;
    return 1;
  }
  TDirectory *cafoutdir = fout;
  if (cafmakerdir) {
    cafoutdir = fout->mkdir("cafmaker");
  }
  cafoutdir->cd();

  TTree *cafout = new TTree("cafTree", "");
  cafout->Branch("rec", &SR);

  // **** create flat CAF ****

  std::string flatFilename = output_name;
  auto rootPos = flatFilename.rfind(".root");

  if (rootPos != std::string::npos &&
      rootPos + 5 == flatFilename.size()) {
    flatFilename.replace(rootPos, 5, ".flat.root");
  } else {
    flatFilename += ".flat.root";
  }

  TFile *flatCAFFile = TFile::Open(
      flatFilename.c_str(),
      "RECREATE",
      "",
      ROOT::CompressionSettings(ROOT::kLZ4, 1));

  if (!flatCAFFile || flatCAFFile->IsZombie()) {
    std::cout << "[ERROR]: Failed to create " << flatFilename << std::endl;
    return 1;
  }

  TDirectory *flatCAFDir = flatCAFFile;

  if (cafmakerdir) {
    flatCAFDir = flatCAFFile->mkdir("cafmaker");
  }

  flatCAFDir->cd();

  TTree *flatCAFTree = new TTree("cafTree", "cafTree");

  auto flatCAFRecord =
      new flat::Flat<caf::StandardRecord>(flatCAFTree, "rec", "", 0);

  // **** globalTree ****

  caf::SRGlobal *gl = nullptr;
  auto global = fin->Get<TTree>("globalTree");
  if (global) {
    global->SetBranchAddress("global", &gl);
    global->GetEntry(0);
    gl->UpdateVersionInformation();
  } else {
    gl = new caf::SRGlobal();
  }

  TTree *globalout = new TTree("globalTree", "");
  globalout->Branch("global", &gl);

  TTree *globaloutFlat = new TTree("globalTree", "");
  globaloutFlat->Branch("global", &gl);

  // **** fluxweighter ****

  auto &fw = FluxWeighter::Get();

  auto get_param_index = [&](std::string const &pname) -> int {
    for (size_t i = 0; i < gl->wgts.flux_params.size(); ++i) {
      if (gl->wgts.flux_params[i].name == pname) {
        return i;
      }
    }
    return -1;
  };

  std::vector<int> focussing_param_indexes, hadprod_param_indexes;
  int max_idx = 0;
  for (size_t fpi = 0; fpi < fw.GetNFocussingParams(); fpi++) {
    auto nm = fw.GetFocussingParamName(fpi);
    auto pidx = get_param_index(nm);
    if (pidx == -1) {
      caf::SRSystParamHeader ph;
      ph.vals = std::vector<float>{0, 1};
      ph.name = nm;
      ph.id = 3000 + fpi;
      focussing_param_indexes.push_back(gl->wgts.flux_params.size());
      gl->wgts.flux_params.push_back(ph);
    } else {
      focussing_param_indexes.push_back(pidx);
    }
    max_idx = std::max(max_idx, focussing_param_indexes.back());
  }

  for (size_t hppi = 0; hppi < fw.GetNHadProdPCAComponents(); hppi++) {
    auto nm =
        std::string("FluxHadronProductionPCAComponent_") +
        std::to_string(hppi);

    auto pidx = get_param_index(nm);
    if (pidx == -1) {
      caf::SRSystParamHeader ph;
      ph.vals = std::vector<float>{0, 1};
      ph.name = nm;
      ph.id = 3500 + hppi;
      hadprod_param_indexes.push_back(gl->wgts.flux_params.size());
      gl->wgts.flux_params.push_back(ph);
    } else {
      hadprod_param_indexes.push_back(pidx);
    }
    max_idx = std::max(max_idx, hadprod_param_indexes.back());
  }

  // The global information is identical in the standard and flat CAFs.
  globalout->Fill();
  globaloutFlat->Fill();

  // **** process CAF entries ****

  // bookkeeping for the end-of-job summary
  Long64_t n_hornI_nonpos = 0, n_nu = 0, n_baseline_nan = 0, n_nd = 0;

  for (Long64_t i = 0; i < ents; ++i) {
    caf->GetEntry(i);

    if (!(SR->beam.hornI > 0)) {
      n_hornI_nonpos++;
    }
    bool is_neutrino_mode =
        (force_numode == -1) ? (SR->beam.hornI > 0) : bool(force_numode);

#ifdef DAFT_VERBOSE
    std::cout << "CAF SR: #" << i << std::endl;
#endif
    int nui = 0;
    for (auto &nu : SR->mc.nu) {
      n_nu++;
      if (std::isnan(nu.baseline)) {
        n_baseline_nan++;
      }
      bool isND = (force_nd == -1) ? (nu.baseline < 1000) : bool(force_nd);
      if (isND) {
        n_nd++;
      }
      auto ratios = ana::GetFluxWeights(nu, is_neutrino_mode, isND);

#ifdef DAFT_VERBOSE
      std::cout << "  Neutrino # " << nui++ << ", PDG: " << nu.pdgorig
                << std::endl;
      std::cout << "  Focussing ratios: [ ";
      for (auto r : ratios.first) {
        std::cout << r << ", ";
      }

      std::cout << " ]\n  HadronProduction ratios: [ ";
      for (auto r : ratios.second) {
        std::cout << r << ", ";
      }
      std::cout << " ]" << std::endl;
#endif

      if (nu.flux_systs.size() <= max_idx) {
        nu.flux_systs.resize(max_idx + 1);
      }

      for (size_t fpi = 0; fpi < fw.GetNFocussingParams(); fpi++) {
        nu.flux_systs[focussing_param_indexes[fpi]].weights =
            std::vector<float>{1, ratios.first[fpi]};
      }

      for (size_t hppi = 0; hppi < fw.GetNHadProdPCAComponents(); hppi++) {
        nu.flux_systs[hadprod_param_indexes[hppi]].weights =
            std::vector<float>{1, ratios.second[hppi]};
      }
    }

    // Fill standard CAF
    cafout->Fill();

    // Fill flat CAF using the already updated StandardRecord
    flatCAFRecord->Clear();
    flatCAFRecord->Fill(*SR);
    flatCAFTree->Fill();
  }

  std::cout << "Summary: " << ents << " spills, " << n_nu
            << " true interactions; " << n_nd << " weighted with ND tables, "
            << (n_nu - n_nd) << " with FD tables." << std::endl;
  if ((force_numode == -1) && n_hornI_nonpos) {
    std::cout << "[WARN]: " << n_hornI_nonpos << "/" << ents
              << " spills have beam.hornI <= 0 and were weighted with RHC "
                 "(antineutrino-mode) tables. If this is an FHC sample, rerun "
                 "with --fhc."
              << std::endl;
  }
  if ((force_nd == -1) && n_baseline_nan) {
    std::cout << "[WARN]: " << n_baseline_nan << "/" << n_nu
              << " interactions have baseline = NaN and were weighted with FD "
                 "tables. If this is an ND sample, rerun with --nd."
              << std::endl;
  }

  // **** copy auxilary trees

  auto copyAuxiliaryTrees = [&](TFile *output) {
    output->cd();

    auto mvat = fin->Get<TTree>("mvaTree");
    if (mvat) {
      mvat->CloneTree(-1, "fast");
    }

    auto metat = fin->Get<TTree>("meta");
    if (metat) {
      metat->CloneTree(-1, "fast");
    }

    auto gtree = fin->Get<TTree>("genieEvt");
    if (gtree) {
      gtree->CloneTree(-1, "fast");
    }
  };

  copyAuxiliaryTrees(fout);
  copyAuxiliaryTrees(flatCAFFile);

  // write and close output files

  fout->cd();
  fout->Write();
  fout->Close();

  flatCAFFile->cd();
  flatCAFFile->Write();
  flatCAFFile->Close();

  fin->Close();

  std::cout << "Created standard CAF: " << output_name << std::endl;
  std::cout << "Created flat CAF:     " << flatFilename << std::endl;
}