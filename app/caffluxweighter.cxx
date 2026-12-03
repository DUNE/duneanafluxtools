#include "duneanafluxtools/CAFInterface.h"
#include "duneanafluxtools/FluxWeighter.h"

#include "duneanaobj/StandardRecord/SRGlobal.h"
#include "duneanaobj/StandardRecord/StandardRecord.h"

#include "TFile.h"
#include "TTree.h"

#include "ROOT/RNTuple.hxx"
#include "ROOT/RNTupleModel.hxx"
#include "ROOT/RNTupleReader.hxx"
#include "ROOT/RNTupleWriter.hxx"

#include <chrono>
#include <iomanip>
#include <memory>
#include <variant>

// #define DAFT_VERBOSE

int ProcessInputTTree(std::string const &infn, std::string const &outfn,
                      bool write_rntuple, bool isND, bool isnumode) {

  TFile *fin = TFile::Open(infn.c_str(), "READ");
  if (!fin) {
    std::cout << "[ERROR]: Failed to open " << infn << " for reading."
              << std::endl;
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
              << infn << "." << std::endl;

    return 1;
  }

  caf::StandardRecord *SR = nullptr;
  caf->SetBranchAddress("rec", &SR);
  Long64_t ents = caf->GetEntries();
  std::cout << "Input cafTree has " << ents << " entries." << std::endl;

  TFile *fout = TFile::Open(outfn.c_str(), "RECREATE");
  TDirectory *dout = fout;
  if (cafmakerdir) {
    dout = fout->mkdir("cafmaker");
  }

  auto model = ROOT::RNTupleModel::Create();
  auto fldRec = model->MakeField<caf::StandardRecord>("rec");

  std::variant<std::unique_ptr<ROOT::RNTupleWriter>, TTree *> writer;

  if (write_rntuple) {
    writer = ROOT::RNTupleWriter::Append(std::move(model), "cafRNTuple", *dout);
  } else {
    auto tree = new TTree("cafTree", "");
    tree->Branch("rec", &SR);
    writer = tree;
  }

  TTree *globalout = nullptr;
  caf::SRGlobal *gl = nullptr;
  auto global = fin->Get<TTree>("globalTree");
  if (global) {
    global->SetBranchAddress("global", &gl);
    global->GetEntry(0);
    gl->UpdateVersionInformation();
  } else {
    gl = new caf::SRGlobal();
  }
  globalout = new TTree("globalTree", "");
  globalout->Branch("global", &gl);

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
        std::string("FluxHadronProductionPCAComponent_") + std::to_string(hppi);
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

  globalout->Fill();

  for (Long64_t i = 0; i < ents; ++i) {
    caf->GetEntry(i);

#ifdef DAFT_VERBOSE
    std::cout << "CAF SR: #" << i << std::endl;
#endif
    int nui = 0;
    for (auto &nu : SR->mc.nu) {
      nu.baseline = 574;
      if (!isND) {
        nu.baseline = 1300E3;
      }
      auto ratios = ana::GetFluxWeights(nu, isnumode);

#ifdef DAFT_VERBOSE
      std::cout << "  Neutrino # " << nui++ << ", PDG: " << nu.pdgorig
                << std::endl;
      std::cout << "  Focussing ratios: [ ";
      for (auto r : ratios.first) {
        std::cout << r << ", ";
      }
#endif

#ifdef DAFT_VERBOSE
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

    if (write_rntuple) {
      *fldRec = *SR;
    }

    // call fill regardless of the type
    std::visit([](auto &&arg) { arg->Fill(); }, writer);
  }

  // fast clone other trees
  fout->cd();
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

  if (!write_rntuple) {
    fout->Write();
    fout->Close();
  } // else we trust rntuple to do this for us
  return 0;
}

int ProcessInputRNTuple(std::string const &infn, std::string const &outfn,
                        bool isND, bool isnumode) {
  TFile *fin = TFile::Open(infn.c_str(), "READ");
  if (!fin) {
    std::cout << "[ERROR]: Failed to open " << infn << " for reading."
              << std::endl;
    return 1;
  }
  TFile *fout = TFile::Open(outfn.c_str(), "RECREATE");

  auto gl_model_in = ROOT::RNTupleModel::Create();
  auto gl_in = gl_model_in->MakeField<caf::SRGlobal>("global");
  auto gl_rdr = ROOT::RNTupleReader::Open(
      std::move(gl_model_in), *fin->Get<ROOT::RNTuple>("globalRNTuple"));
  gl_rdr->LoadEntry(0);

  auto gl_model_out = ROOT::RNTupleModel::Create();
  auto gl_out = gl_model_out->MakeField<caf::SRGlobal>("global");
  auto gl_wrtr = ROOT::RNTupleWriter::Append(std::move(gl_model_out),
                                             "globalRNTuple", *fout);

  auto &fw = FluxWeighter::Get();

  *gl_out = *gl_in;

  auto get_param_index = [&](std::string const &pname) -> int {
    for (size_t i = 0; i < gl_out->wgts.flux_params.size(); ++i) {
      if (gl_out->wgts.flux_params[i].name == pname) {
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
      focussing_param_indexes.push_back(gl_out->wgts.flux_params.size());
      std::cout << "didn't find existing parameter named: " << nm
                << ", adding new entry at " << gl_out->wgts.flux_params.size()
                << std::endl;
      gl_out->wgts.flux_params.push_back(ph);
    } else {
      std::cout << "found existing flux parameter entry: " << nm
                << " at index: " << pidx
                << ". Overwriting with updated weights." << std::endl;
      focussing_param_indexes.push_back(pidx);
    }
    max_idx = std::max(max_idx, focussing_param_indexes.back());
  }

  for (size_t hppi = 0; hppi < fw.GetNHadProdPCAComponents(); hppi++) {
    auto nm =
        std::string("FluxHadronProductionPCAComponent_") + std::to_string(hppi);
    auto pidx = get_param_index(nm);
    if (pidx == -1) {
      caf::SRSystParamHeader ph;
      ph.vals = std::vector<float>{0, 1};
      ph.name = nm;
      ph.id = 3500 + hppi;
      hadprod_param_indexes.push_back(gl_out->wgts.flux_params.size());
      std::cout << "didn't find existing parameter named: " << nm
                << ", adding new entry at " << gl_out->wgts.flux_params.size()
                << std::endl;
      gl_out->wgts.flux_params.push_back(ph);
    } else {
      std::cout << "found existing flux parameter entry: " << nm
                << " at index: " << pidx
                << ". Overwriting with updated weights." << std::endl;
      hadprod_param_indexes.push_back(pidx);
    }
    max_idx = std::max(max_idx, hadprod_param_indexes.back());
  }

  gl_wrtr->Fill();

  auto rec_model_in = ROOT::RNTupleModel::Create();
  auto rec_in = rec_model_in->MakeField<caf::StandardRecord>("rec");
  auto rec_rdr = ROOT::RNTupleReader::Open(
      std::move(rec_model_in), *fin->Get<ROOT::RNTuple>("cafRNTuple"));

  auto rec_model_out = ROOT::RNTupleModel::Create();
  auto rec_out = rec_model_out->MakeField<caf::StandardRecord>("rec");
  auto rec_wrtr = ROOT::RNTupleWriter::Append(std::move(rec_model_out),
                                              "cafRNTuple", *fout);

  const auto start{std::chrono::steady_clock::now()};

  size_t nents = rec_rdr->GetNEntries();
  std::cout << "Processed " << 0 << "/" << nents << " records." << std::flush;
  for (auto const &i : *rec_rdr) {
    rec_rdr->LoadEntry(i);

    *rec_out = *rec_in;

    if (i && !(i % (isND ? 50 : 1000))) {
      double ev_s = float(i) / (std::chrono::duration<double>{
                                   std::chrono::steady_clock::now() - start}
                                    .count());

      std::cout << "\rProcessed " << i << "/" << nents << " records. ("
                << std::setprecision(3) << ev_s << " rec/s, ~"
                << std::setprecision(3) << ((nents - i) / (ev_s * 60.0))
                << " min left)" << std::flush;
    }

    int nui = 0;
    for (auto &nu : rec_out->mc.nu) {
      nu.baseline = 574;
      if (!isND) {
        nu.baseline = 1300E3;
      }
      auto ratios = ana::GetFluxWeights(nu, isnumode);

#ifdef DAFT_VERBOSE
      std::cout << "  Neutrino # " << nui++ << ", PDG: " << nu.pdgorig
                << std::endl;
      std::cout << "  Focussing ratios: [ ";
      for (auto r : ratios.first) {
        std::cout << r << ", ";
      }
#endif

#ifdef DAFT_VERBOSE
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
    rec_wrtr->Fill();
  }
  std::cout << "\rProcessed " << nents << "/" << nents << " records."
            << std::endl;

  return 0;
}

int main(int argc, char const *argv[]) {

  if (argc < 3) {
    bool ask_help = (argc > 1) && ((argv[1] == "-h") || (argv[1] == "--help") ||
                                   (argv[1] == "-?"));
    std::cout
        << "RUNLIKE: " << argv[0]
        << "[--rntuple-read --rntuple-write] input_caf.root output_caf.root"
        << std::endl;
    return !ask_help;
  }

  int input_index = 1;

  bool write_rntuple = false;
  bool read_rntuple = false;
  bool isND = true;
  bool isnumode = true;
  while (argv[input_index][0] == '-') {
    if (std::string(argv[input_index]) == "--rntuple-write") {
      write_rntuple = true;
    }
    if (std::string(argv[input_index]) == "--rntuple-read") {
      read_rntuple = true;
    }
    if (std::string(argv[input_index]) == "--fd") {
      isND = false;
    }
    if (std::string(argv[input_index]) == "--nubarmode") {
      isnumode = false;
    }
    input_index++;
  }

  if (read_rntuple) {
    return ProcessInputRNTuple(argv[input_index], argv[input_index + 1], isND,
                               isnumode);

  } else {
    return ProcessInputTTree(argv[input_index], argv[input_index + 1],
                             write_rntuple, isND, isnumode);
  }
}
