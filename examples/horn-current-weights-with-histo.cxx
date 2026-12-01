// dumpweights.cxx — stampa i pesi di mc.nu.flux_systs di un CAF, per un parametro,
// e riempie/disegna gli istogrammi nominale e pesati per confrontarli con my_analysis_syst.C.
// Stessa struttura di duneanafluxtools-dumpratios (che sappiamo compilare e girare).
//
// Uso: ./dumpweights file.root [idx=13] [maxEntries=50]
//   idx        = posizione del parametro in flux_params (13 = HornCurrent)
//   maxEntries = numero di entry da leggere (0 o negativo = tutte)
//
// Output:
//   dumpweights_truth.png / dumpweights_reco.png   confronto nominale vs pesati
//   dumpweights_histos.root                        gli istogrammi (per sovrapporli all'altro codice)
//
// Formula dei pesi (identica a FluxDialSyst::Shift in my_analysis_syst.C):
//   weight(sigma) = w[0] + sigma * (w[1] - w[0])
//   sigma = 0  -> w[0]            (NON 1, a meno che w[0] == 1)
//   sigma = +1 -> w[1]
//   sigma = -1 -> 2*w[0] - w[1]
// "Nominale" qui = peso 1 per ogni evento (Nominal() di CAFAna, senza shift).

#include "duneanaobj/StandardRecord/StandardRecord.h"
#include "duneanaobj/StandardRecord/Navigate.h"

#include "TFile.h"
#include "TTree.h"
#include "TROOT.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>

// Metti a 0 se la parte reco non compila nella tua versione di duneanaobj
// (usa SR->common.ixn.sandreco, ixn.truth[0], ixn.Enu.calo come in my_analysis_syst.C).
#define WITH_RECO 1

// stesso binning di my_analysis_syst.C
static const int    kNBins = 50;
static const double kXMin  = 0.;
static const double kXMax  = 20.;

struct WHists {
  TH1D *nom, *w0, *m1, *p1;

  WHists(const std::string &tag, const std::string &title, const std::string &xtitle) {
    auto mk = [&](const char *suf) {
      auto *h = new TH1D((tag + "_" + suf).c_str(),
                         (title + ";" + xtitle + ";Events").c_str(),
                         kNBins, kXMin, kXMax);
      h->Sumw2();
      return h;
    };
    nom = mk("nominal");   // peso 1
    w0  = mk("sigma0");    // peso w[0]
    m1  = mk("minus1");    // peso 2*w[0] - w[1]
    p1  = mk("plus1");     // peso w[1]
  }

  void Fill(double E, double w0v, double w1v) {
    nom->Fill(E);
    w0->Fill(E, w0v);
    m1->Fill(E, w0v - (w1v - w0v));
    p1->Fill(E, w1v);
  }
};

static void DrawComparison(const WHists &H, const std::string &png)
{
  gStyle->SetOptStat(0);

  TCanvas c(("c_" + png).c_str(), "", 800, 800);
  TPad *pu = new TPad("pu", "", 0, 0.30, 1, 1.0);
  TPad *pl = new TPad("pl", "", 0, 0.00, 1, 0.30);
  pu->SetBottomMargin(0.02);
  pl->SetTopMargin(0.03);
  pl->SetBottomMargin(0.32);
  pu->Draw();
  pl->Draw();

  // stili
  H.nom->SetLineColor(kBlack);      H.nom->SetLineWidth(2);
  H.w0 ->SetLineColor(kGreen + 2);  H.w0 ->SetLineWidth(2);
  H.m1 ->SetLineColor(kBlue + 1);   H.m1 ->SetLineWidth(2); H.m1->SetLineStyle(2);
  H.p1 ->SetLineColor(kRed + 1);    H.p1 ->SetLineWidth(2);

  // pad superiore
  pu->cd();
  const double ymax = std::max({H.nom->GetMaximum(), H.w0->GetMaximum(),
                                H.m1->GetMaximum(),  H.p1->GetMaximum()});
  H.nom->SetMaximum(ymax * 1.3);
  H.nom->SetMinimum(0);
  H.nom->GetXaxis()->SetLabelSize(0);
  H.nom->GetXaxis()->SetTitleSize(0);
  H.nom->Draw("HIST");
  H.w0->Draw("HIST SAME");
  H.m1->Draw("HIST SAME");
  H.p1->Draw("HIST SAME");
  H.nom->Draw("HIST SAME");   // nominale sopra

  TLegend leg(0.62, 0.62, 0.89, 0.89);
  leg.SetBorderSize(0);
  leg.AddEntry(H.nom, "Nominal (w = 1)", "l");
  leg.AddEntry(H.w0,  "#sigma = 0 (w[0])", "l");
  leg.AddEntry(H.m1,  "HornCurrent -1 #sigma", "l");
  leg.AddEntry(H.p1,  "HornCurrent +1 #sigma", "l");
  leg.Draw();

  // pad inferiore: rapporti al nominale (stessi eventi -> errori correlati, li azzero)
  pl->cd();
  auto ratio = [&](TH1D *h, const char *n) {
    auto *r = (TH1D *)h->Clone(n);
    r->Divide(H.nom);
    for (int b = 1; b <= r->GetNbinsX(); ++b) r->SetBinError(b, 0);
    return r;
  };
  TH1D *r0 = ratio(H.w0, (std::string(H.w0->GetName()) + "_ratio").c_str());
  TH1D *rm = ratio(H.m1, (std::string(H.m1->GetName()) + "_ratio").c_str());
  TH1D *rp = ratio(H.p1, (std::string(H.p1->GetName()) + "_ratio").c_str());

  // range 0.5-1.5: se w[0] e' lontano da 1 il rapporto esce dalla scala stretta
  rm->SetMinimum(0.5);
  rm->SetMaximum(1.5);
  rm->GetXaxis()->SetTitle(H.nom->GetXaxis()->GetTitle());
  rm->GetYaxis()->SetTitle("Ratio to nominal");
  rm->GetXaxis()->SetLabelSize(0.10);
  rm->GetXaxis()->SetTitleSize(0.12);
  rm->GetXaxis()->SetTitleOffset(1.0);
  rm->GetYaxis()->SetLabelSize(0.09);
  rm->GetYaxis()->SetTitleSize(0.10);
  rm->GetYaxis()->SetTitleOffset(0.45);
  rm->GetYaxis()->SetNdivisions(505);
  rm->Draw("HIST");
  r0->Draw("HIST SAME");
  rp->Draw("HIST SAME");

  TLine l1(kXMin, 1., kXMax, 1.);
  l1.SetLineStyle(2);
  l1.Draw();

  c.SaveAs(png.c_str());
}

int main(int argc, char const *argv[])
{
  if (argc < 2) {
    std::cout << "RUNLIKE: " << argv[0] << " input_caf.root [idx=13] [maxEntries=50]" << std::endl;
    return 1;
  }
  const int idx = (argc > 2) ? std::atoi(argv[2]) : 13;
  Long64_t maxEnt = (argc > 3) ? std::atoll(argv[3]) : 50;

  gROOT->SetBatch(true);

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

  if (maxEnt <= 0) maxEnt = caf->GetEntries();
  const Long64_t ents = std::min<Long64_t>(caf->GetEntries(), maxEnt);
  std::cout << "Entries: " << caf->GetEntries() << "  (ne leggo " << ents
            << ")   parametro idx=" << idx << std::endl;

  // file di output aperto PRIMA di creare gli istogrammi, cosi' ci finiscono dentro
  TFile *fout = TFile::Open("dumpweights_histos.root", "RECREATE");
  WHists Htruth("truth", "True nu energy", "True Nu Energy (GeV)");
#if WITH_RECO
  WHists Hreco("reco", "Reco nu energy (sandreco)", "Reco Nu Energy (GeV)");
#endif

  long nNu = 0, nNoSyst = 0, nShort = 0, nW0zero = 0, nW0one = 0, nW1zero = 0, nPrinted = 0;
  long nIxn = 0, nIxnNoTruth = 0, nIxnNoNu = 0, nIxnNoSyst = 0;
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

      Htruth.Fill(nu.E, w0, w1);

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

#if WITH_RECO
    // stesso schema di FluxDialSyst::Shift: interazione reco -> truth[0] -> mc.nu
    for (auto const &ixn : SR->common.ixn.sandreco) {
      ++nIxn;
      if (ixn.truth.empty()) { ++nIxnNoTruth; continue; }

      auto const *nu = caf::FindInteraction(SR->mc, ixn.truth[0]);
      if (!nu) { ++nIxnNoNu; continue; }

      if ((int)nu->flux_systs.size() <= idx) { ++nIxnNoSyst; continue; }
      auto const &w = nu->flux_systs[idx].weights;
      if (w.size() < 2) { ++nIxnNoSyst; continue; }

      Hreco.Fill(ixn.Enu.calo, w[0], w[1]);
    }
#endif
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

#if WITH_RECO
  std::cout << "\n--- Interazioni sandreco ---\n"
            << "interazioni lette         : " << nIxn << "\n"
            << "senza truth               : " << nIxnNoTruth << "\n"
            << "truth non trovata in mc   : " << nIxnNoNu << "\n"
            << "senza flux_systs/weights  : " << nIxnNoSyst << std::endl;
#endif

  // integrali, utili per un confronto rapido con l'altro codice
  std::cout << "\n--- Integrali (truth) ---\n"
            << "nominal : " << Htruth.nom->Integral() << "\n"
            << "sigma 0 : " << Htruth.w0->Integral()  << "\n"
            << "-1 sigma: " << Htruth.m1->Integral()  << "\n"
            << "+1 sigma: " << Htruth.p1->Integral()  << std::endl;
#if WITH_RECO
  std::cout << "--- Integrali (reco) ---\n"
            << "nominal : " << Hreco.nom->Integral() << "\n"
            << "sigma 0 : " << Hreco.w0->Integral()  << "\n"
            << "-1 sigma: " << Hreco.m1->Integral()  << "\n"
            << "+1 sigma: " << Hreco.p1->Integral()  << std::endl;
#endif

  DrawComparison(Htruth, "dumpweights_truth.png");
#if WITH_RECO
  DrawComparison(Hreco, "dumpweights_reco.png");
#endif

  fout->Write();
  fout->Close();
  fin->Close();
  return 0;
}