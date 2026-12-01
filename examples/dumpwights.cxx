// dumpweights.cxx — stampa i pesi di mc.nu.flux_systs di un CAF, per un parametro.
// Stessa struttura di duneanafluxtools-dumpratios (che sappiamo compilare e girare).
//
// Uso: ./dumpweights file.root [idx=13] [maxEntries=50]
//   idx = posizione del parametro in flux_params (13 = HornCurrent)

#include "duneanaobj/StandardRecord/StandardRecord.h"

#include "TFile.h"
#include "TTree.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>

int main(int argc, char const *argv[])
{
  if (argc < 2) {
    std::cout << "RUNLIKE: " << argv[0] << " input_caf.root [idx=13] [maxEntries=50]" << std::endl;
    return 1;
  }
  const int idx = (argc > 2) ? std::atoi(argv[2]) : 13;
  const Long64_t maxEnt = (argc > 3) ? std::atoll(argv[3]) : 50;

  TFile *fin = TFile::Open(argv[1], "READ");
  if (!fin || fin->IsZombie()) {
    std::cout << "[ERROR]: cannot open " << argv[1] << std::endl;
    return 1;
  }
  TTree *caf = fin->Get<TTree>("cafTree");
  if (!caf) caf = fin->Get<TTree>("cafmaker/cafTree");
  if (!caf) {
    std::cout << "[ERROR]: cafTree not found" << std::endl;
    return 1;
  }

  caf::StandardRecord *SR = nullptr;
  caf->SetBranchAddress("rec", &SR);

  const Long64_t ents = std::min<Long64_t>(caf->GetEntries(), maxEnt);
  std::cout << "Entries: " << caf->GetEntries() << "  (ne leggo " << ents
            << ")   parametro idx=" << idx << std::endl;

  long nNu = 0, nNoSyst = 0, nShort = 0, nW0zero = 0, nW0one = 0, nW1zero = 0, nPrinted = 0;
  double minW0 = 1e30, maxW0 = -1e30, minW1 = 1e30, maxW1 = -1e30;
  std::map<size_t, long> sizeHist;   // lunghezza di flux_systs -> quanti neutrini

  for (Long64_t e = 0; e < ents; ++e) {
    caf->GetEntry(e);

    for (size_t i = 0; i < SR->mc.nu.size(); ++i) {
      auto const &nu = SR->mc.nu[i];
      ++nNu;
      ++sizeHist[nu.flux_systs.size()];

      if ((int)nu.flux_systs.size() <= idx) { ++nNoSyst; continue; }

      auto const &w = nu.flux_systs[idx].weights;
      if (w.size() < 2) { ++nShort; continue; }

      const double w0 = w[0], w1 = w[1];
      if (w0 == 0) ++nW0zero;
      if (w0 == 1) ++nW0one;
      if (w1 == 0) ++nW1zero;
      minW0 = std::min(minW0, w0);  maxW0 = std::max(maxW0, w0);
      minW1 = std::min(minW1, w1);  maxW1 = std::max(maxW1, w1);

      if (nPrinted < 15) {
        // nu.id: se non compila nella tua versione di duneanaobj, toglilo
        std::cout << "entry " << e << " nu[" << i << "] id=" << nu.id
                  << " E=" << nu.E << " pdgorig=" << nu.pdgorig
                  << "  flux_systs.size=" << nu.flux_systs.size()
                  << "  weights.size=" << w.size()
                  << "  w0=" << w0 << " w1=" << w1 << std::endl;
        ++nPrinted;
      }
    }
  }

  std::cout << "\n--- Riepilogo (idx=" << idx << ") ---\n"
            << "neutrini veri letti       : " << nNu << "\n"
            << "flux_systs troppo corto   : " << nNoSyst << "\n"
            << "weights con meno di 2 nodi: " << nShort << "\n"
            << "w0 == 0                   : " << nW0zero << "\n"
            << "w0 == 1                   : " << nW0one << "\n"
            << "w1 == 0                   : " << nW1zero << "\n"
            << "w0 min/max                : " << minW0 << " / " << maxW0 << "\n"
            << "w1 min/max                : " << minW1 << " / " << maxW1 << "\n"
            << "dimensioni di flux_systs  : ";
  for (auto const &kv : sizeHist) std::cout << kv.first << " (x" << kv.second << ")  ";
  std::cout << std::endl;
  return 0;
}