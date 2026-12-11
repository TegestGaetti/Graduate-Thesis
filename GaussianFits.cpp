#include <iostream>
#include <string>
#include "TFile.h"
#include "TTree.h"
#include "TH1.h"
#include "TCanvas.h"
#include "RooWorkspace.h"
#include "RooRealVar.h"
#include "RooAbsPdf.h"
#include "RooDataSet.h"
#include "RooDataHist.h"
#include "RooPlot.h"
#include "RooFitResult.h"
#include "RooArgSet.h"
#include "RooArgList.h"
#include "RooFit.h"

using namespace RooFit;
using namespace std;


void workSpaceGaussian(string inFile, string treeName, bool isSignalVal = false)
{
    //------------------------ LOAD TREE ---------------------
    TFile *f = TFile::Open(inFile.c_str(), "READ");
    if (!f || f->IsZombie()) {
        cerr << "Error opening file: " << inFile << endl;
        return;
    }

    TTree *myTree = (TTree*)f->Get(treeName.c_str());
    if (!myTree) {
        cerr << "Error finding tree '" << treeName << "'!" << endl;
        f->Close();
        return;
    }

    for (const char *b : {"Mbc", "deltaE", "isSignal"}) {
        if (!myTree->GetBranch(b)) {
            cerr << "Branch '" << b << "' not found in tree '" << treeName << "'!" << endl;
            f->Close();
            return;
        }
    }

    //------------------------ MODEL BUILDING ---------------------
 
    RooWorkspace w("w", kTRUE);

   // Mbc gaussian functions
    w.factory("Gaussian::gMbc1(Mbc[5.27,5.30], mbc_mean1[5.279,5.27,5.30], mbc_s1[0.003,0.0005,0.01])");
    w.factory("Gaussian::gMbc2(Mbc, mbc_mean2[5.279,5.27,5.30], mbc_s2[0.006,0.001,0.03])");
    w.factory("SUM::doubleGMbc(mbc_frac[0.8,0.3,1.0]*gMbc1, gMbc2)");

    RooRealVar *mbc_m1 = w.var("mbc_mean1"), *mbc_m2 = w.var("mbc_mean2");
    RooRealVar *mbc_s1 = w.var("mbc_s1"),    *mbc_s2 = w.var("mbc_s2");
    
    RooRealVar *mbc = w.var("Mbc");
    RooAbsPdf  *doubGaussMbc = w.pdf("doubleGMbc");
    

    // DE gaussian functions
    w.factory("Gaussian::gDE1(deltaE[-0.2,0.2], de_mean1[-0.0006638,-0.2,0.2], de_s1[0.01,0.001,0.1])");
    w.factory("Gaussian::gDE2(deltaE, de_mean2[-0.0006638,-0.2,0.2], de_s2[0.03,0.001,0.1])");
    w.factory("SUM::doubleGDE(de_frac[0.8,0.3,1.0]*gDE1, gDE2)");
    
    RooRealVar *de_m1  = w.var("de_mean1"),  *de_m2  = w.var("de_mean2");
    RooRealVar *de_s1  = w.var("de_s1"),     *de_s2  = w.var("de_s2");
    RooRealVar *DE  = w.var("deltaE");
    
    RooAbsPdf  *doubGaussDE  = w.pdf("doubleGDE");
   
    
    
    //------------------------ DATA + FIT ---------------------
    
    
    RooRealVar isSignal("isSignal", "isSignal", 0, 1);
    TString filter = isSignalVal ? "isSignal == 1" : "isSignal == 0";

    RooDataSet dataMbc("dataMbc", "Mbc data", RooArgSet(*mbc, isSignal), Import(*myTree), Cut(filter.Data()));
    RooDataSet dataDE ("dataDE",  "deltaE data", RooArgSet(*DE, isSignal), Import(*myTree), Cut(filter.Data()));

    cout << "Imported " << dataMbc.numEntries() << " events (Mbc), "
         << dataDE.numEntries() << " events (deltaE)" << endl;

    RooFitResult *resultMbc = doubGaussMbc->fitTo(dataMbc, Save());
    RooFitResult *resultDE  = doubGaussDE->fitTo(dataDE, Save());

    
    
    
    //------------------------ Mbc PLOT ---------------------
    
    const char *decayTitle = "B^{0} #rightarrow J/#psi(e^{+}e^{-}) K_{S}^{0}(#pi^{+}#pi^{-})";
    
    
    TCanvas *cMbc = new TCanvas("cMbc", "Mbc after fit", 800, 600);
    RooPlot *frameMbc = mbc->frame();
    dataMbc.plotOn(frameMbc, Name("dataMbc"), MarkerStyle(20), MarkerSize(0.7));
    doubGaussMbc->plotOn(frameMbc, VisualizeError(*resultMbc));
    doubGaussMbc->plotOn(frameMbc, Name("Total Fit"), LineColor(kBlue));
    doubGaussMbc->plotOn(frameMbc, Components("gMbc1"), Name("core"), LineStyle(kDashed), LineColor(kRed), LineWidth(4),
                         FillColor(TColor::GetColorTransparent(kRed, 0.15)), DrawOption("F"));
    doubGaussMbc->plotOn(frameMbc, Components("gMbc2"), Name("broad"), LineStyle(kDashed), LineColor(kGreen + 2), LineWidth(4),
                         FillColor(TColor::GetColorTransparent(kGreen + 2, 0.20)), DrawOption("F"));

    frameMbc->SetTitle(Form("Double Gaussian fit on M_{bc} (%s)", decayTitle));
    frameMbc->GetYaxis()->SetTitle("# Events");
    frameMbc->GetXaxis()->SetTitle("M_{bc} [GeV]");
    frameMbc->GetXaxis()->CenterTitle(kTRUE);
    frameMbc->GetYaxis()->CenterTitle(kTRUE);
    gPad->SetLeftMargin(0.15);
    frameMbc->Draw();

    TLegend *legMbc = new TLegend(0.60, 0.65, 0.90, 0.90);
    legMbc->SetBorderSize(1);
    legMbc->SetFillStyle(0);
    legMbc->SetTextSize(0.03);
    legMbc->AddEntry(frameMbc->findObject("dataMbc"), "MC signal", "lep");
    legMbc->AddEntry(frameMbc->findObject("Total Fit"), "Total fit", "l");
    legMbc->AddEntry(frameMbc->findObject("core"), "Gaussian 1 (core)", "l");
    legMbc->AddEntry((TObject*)0, Form("  #mu = %.4f, #sigma = %.4f", mbc_m1->getVal(), mbc_s1->getVal()), "");
    legMbc->AddEntry(frameMbc->findObject("broad"), "Gaussian 2 (broad)", "l");
    legMbc->AddEntry((TObject*)0, Form("  #mu = %.4f, #sigma = %.4f", mbc_m2->getVal(), mbc_s2->getVal()), "");
    legMbc->Draw();

    //------------------------ deltaE PLOT ---------------------
    
    
    TCanvas *cDE = new TCanvas("cDE", "deltaE after fit", 800, 600);
    RooPlot *frameDE = DE->frame();
    dataDE.plotOn(frameDE, Name("dataDE"), MarkerStyle(20), MarkerSize(0.7));
    doubGaussDE->plotOn(frameDE, VisualizeError(*resultDE));
    doubGaussDE->plotOn(frameDE, Name("Total Fit"), LineColor(kBlue));
    doubGaussDE->plotOn(frameDE, Components("gDE1"), Name("core"), LineStyle(kDashed), LineColor(kRed), LineWidth(4),
                        FillColor(TColor::GetColorTransparent(kRed, 0.15)), DrawOption("F"));
    doubGaussDE->plotOn(frameDE, Components("gDE2"), Name("broad"), LineStyle(kDashed), LineColor(kGreen + 2), LineWidth(4),
                        FillColor(TColor::GetColorTransparent(kGreen + 2, 0.20)), DrawOption("F"));

    frameDE->SetTitle(Form("Double Gaussian fit on #Delta E (%s)", decayTitle));
    frameDE->GetYaxis()->SetTitle("# Events");
    frameDE->GetXaxis()->SetTitle("#Delta E [GeV]");
    frameDE->GetXaxis()->CenterTitle(kTRUE);
    frameDE->GetYaxis()->CenterTitle(kTRUE);
    gPad->SetLeftMargin(0.15);
    frameDE->Draw();

    TLegend *legDE = new TLegend(0.60, 0.65, 0.90, 0.90);
    legDE->SetBorderSize(1);
    legDE->SetFillStyle(0);
    legDE->SetTextSize(0.03);
    legDE->AddEntry(frameDE->findObject("dataDE"), "MC signal", "lep");
    legDE->AddEntry(frameDE->findObject("Total Fit"), "Total fit", "l");
    legDE->AddEntry(frameDE->findObject("core"), "Gaussian 1 (core)", "l");
    legDE->AddEntry((TObject*)0, Form("  #mu = %.4f, #sigma = %.4f", de_m1->getVal(), de_s1->getVal()), "");
    legDE->AddEntry(frameDE->findObject("broad"), "Gaussian 2 (broad)", "l");
    legDE->AddEntry((TObject*)0, Form("  #mu = %.4f, #sigma = %.4f", de_m2->getVal(), de_s2->getVal()), "");
    legDE->Draw();
    
    
    //-----------------------------SAVING FILES-----------------------------
    
    gSystem->mkdir("plots", kTRUE);
    cMbc->SaveAs("plots/Mbc_fit.png");
    cDE->SaveAs("plots/deltaE_fit.png");

    
}
