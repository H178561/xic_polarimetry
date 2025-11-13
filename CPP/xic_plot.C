#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TArrow.h"
#include "TLatex.h"
#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <limits>

void xic_plot()
{
    gStyle->SetOptStat(0);
    // Set color palette
    gStyle->SetPalette(kBird);

    std::cout << "Loading Xi_c model0 histograms..." << std::endl;

    // Model0 laden
    std::string fileName = "Root/model0polarimetry_histograms.root";
    TFile *file = TFile::Open(fileName.c_str());
    if (!file || file->IsZombie())
    {
        std::cerr << "Error: Could not open file " << fileName << std::endl;
        return;
    }

    // Load histograms
    TH2D *hDalitz = (TH2D *)file->Get("dalitz2");
    TH2D *hAlphaX = (TH2D *)file->Get("hAlphaX");
    TH2D *hAlphaY = (TH2D *)file->Get("hAlphaY");
    TH2D *hAlphaZ = (TH2D *)file->Get("hAlphaZ");
    TH2D *hAlphaAbs = (TH2D *)file->Get("hAlphaAbs");
    TH2D *hItimesAlphaX = (TH2D *)file->Get("hItimesAlphaX");
    TH2D *hItimesAlphaY = (TH2D *)file->Get("hItimesAlphaY");
    TH2D *hItimesAlphaZ = (TH2D *)file->Get("hItimesAlphaZ");

    if (!hDalitz || !hAlphaX || !hAlphaY || !hAlphaZ || !hAlphaAbs || 
        !hItimesAlphaX || !hItimesAlphaY || !hItimesAlphaZ)
    {
        std::cerr << "Error: Could not load all histograms from " << fileName << std::endl;
        file->Close();
        return;
    }

    std::cout << "All histograms loaded successfully." << std::endl;

    // Get histogram dimensions
    int nx = hAlphaAbs->GetNbinsX();
    int ny = hAlphaAbs->GetNbinsY();
    double xmin = hAlphaAbs->GetXaxis()->GetXmin();
    double xmax = hAlphaAbs->GetXaxis()->GetXmax();
    double ymin = hAlphaAbs->GetYaxis()->GetXmin();
    double ymax = hAlphaAbs->GetYaxis()->GetXmax();

    // Create I*|alpha| histogram
    TH2D *hItimesAlphaAbs = new TH2D("hItimesAlphaAbs",
                                     "#Xi_{c}, I #times |#alpha|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                     nx, xmin, xmax, ny, ymin, ymax);
    
    // Calculate I*|alpha| and mask bins outside Dalitz region
    for (int i = 1; i <= nx; ++i)
    {
        for (int j = 1; j <= ny; ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            double alpha_abs = hAlphaAbs->GetBinContent(i, j);
            
            // Check if bin is outside Dalitz region (intensity = 0 or NaN)
            bool outside_dalitz = (intensity <= 0 || std::isnan(intensity));
            
            if (outside_dalitz)
            {
                // Set all histograms to NaN for bins outside Dalitz region
                hDalitz->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaX->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaY->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaZ->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaAbs->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaX->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaY->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaZ->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaAbs->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
            }
            else if (!std::isnan(alpha_abs))
            {
                hItimesAlphaAbs->SetBinContent(i, j, intensity * alpha_abs);
            }
        }
    }

    std::cout << "Creating plots..." << std::endl;

    // 1. Dalitz Plot
    TCanvas *c_dalitz = new TCanvas("c_dalitz", "Dalitz Plot", 900, 800);
    c_dalitz->SetRightMargin(0.15);
    c_dalitz->SetFillColor(kWhite);
    gPad->SetFillColor(kWhite);
    hDalitz->Draw("COLZ");
    c_dalitz->SaveAs("Plots/model0/dalitz_plot.png");

    // 2. Alpha components (3-panel plot)
    TCanvas *c_components = new TCanvas("c_components", "Alpha Components", 2700, 800);
    c_components->SetFillColor(kWhite);
    c_components->Divide(3, 1);
    
    c_components->cd(1);
    gPad->SetRightMargin(0.15);
    gPad->SetFillColor(kWhite);
    hAlphaX->SetTitle("#Xi_{c}, #alpha_{x}");
    hAlphaX->Draw("COLZ");
    
    c_components->cd(2);
    gPad->SetRightMargin(0.15);
    gPad->SetFillColor(kWhite);
    hAlphaY->SetTitle("#Xi_{c}, #alpha_{y}");
    hAlphaY->Draw("COLZ");
    
    c_components->cd(3);
    gPad->SetRightMargin(0.15);
    gPad->SetFillColor(kWhite);
    hAlphaZ->SetTitle("#Xi_{c}, #alpha_{z}");
    hAlphaZ->Draw("COLZ");
    
    c_components->SaveAs("Plots/model0/alpha_components.png");

    // 3. Alpha absolute value
    TCanvas *c_alpha_abs = new TCanvas("c_alpha_abs", "Alpha Absolute", 900, 800);
    c_alpha_abs->SetRightMargin(0.15);
    c_alpha_abs->SetFillColor(kWhite);
    gPad->SetFillColor(kWhite);
    hAlphaAbs->SetTitle("Polarimetry Magnitude |#alpha| #Xi_{c}");
    hAlphaAbs->Draw("COLZ");
    c_alpha_abs->SaveAs("Plots/model0/alpha_abs.png");

    // 4. Vector Field with arrows
    TCanvas *c_vector = new TCanvas("c_vector", "Polarimetry Vector Field", 900, 800);
    c_vector->SetRightMargin(0.15);
    c_vector->SetFillColor(kWhite);
    gPad->SetFillColor(kWhite);
    hAlphaAbs->Draw("COLZ");
    
    // Draw arrows
    int stride = 6;
    double max_alpha_abs = hAlphaAbs->GetMaximum();
    double base_arrow_length = 0.15 * (xmax - xmin) / nx;

    for (int i = 1; i <= nx; i += stride)
    {
        for (int j = 1; j <= ny; j += stride)
        {
            double s23 = hAlphaAbs->GetXaxis()->GetBinCenter(i);
            double s13 = hAlphaAbs->GetYaxis()->GetBinCenter(j);
            double ax = hAlphaX->GetBinContent(i, j);
            double az = hAlphaZ->GetBinContent(i, j);
            double alpha_abs = hAlphaAbs->GetBinContent(i, j);

            if (alpha_abs > 1e-3)
            {
                double scale = 50.0;
                double arrow_length = base_arrow_length * scale * (alpha_abs / max_alpha_abs);
                double dx = arrow_length * az / alpha_abs;
                double dy = arrow_length * ax / alpha_abs;

                TArrow *arrow = new TArrow(s23, s13, s23 + dx, s13 + dy, 0.005, "|>");
                arrow->SetLineColor(kBlack);
                arrow->SetLineWidth(1 + (int)(3 * alpha_abs / max_alpha_abs));
                arrow->Draw();
            }
        }
    }
    
    hAlphaAbs->SetTitle("Polarimetry Vector Field #Xi_{c} (X: #alpha_{x}, Z: #alpha_{z})");
    c_vector->SaveAs("Plots/model0/vectorfield.png");

    // 5. I*|alpha|
    TCanvas *c_I_alpha_abs = new TCanvas("c_I_alpha_abs", "I times Alpha Abs", 900, 800);
    c_I_alpha_abs->SetRightMargin(0.15);
    c_I_alpha_abs->SetFillColor(kWhite);
    gPad->SetFillColor(kWhite);
    hItimesAlphaAbs->Draw("COLZ");
    c_I_alpha_abs->SaveAs("Plots/model0/I_times_alpha_abs.png");

    // 6. I*alpha components (3-panel plot)
    TCanvas *c_I_components = new TCanvas("c_I_components", "I times Alpha Components", 2700, 800);
    c_I_components->SetFillColor(kWhite);
    c_I_components->Divide(3, 1);
    
    c_I_components->cd(1);
    gPad->SetRightMargin(0.15);
    gPad->SetFillColor(kWhite);
    hItimesAlphaX->SetTitle("#Xi_{c}, I #times #alpha_{x}");
    hItimesAlphaX->Draw("COLZ");
    
    c_I_components->cd(2);
    gPad->SetRightMargin(0.15);
    gPad->SetFillColor(kWhite);
    hItimesAlphaY->SetTitle("#Xi_{c}, I #times #alpha_{y}");
    hItimesAlphaY->Draw("COLZ");
    
    c_I_components->cd(3);
    gPad->SetRightMargin(0.15);
    gPad->SetFillColor(kWhite);
    hItimesAlphaZ->SetTitle("#Xi_{c}, I #times #alpha_{z}");
    hItimesAlphaZ->Draw("COLZ");
    
    c_I_components->SaveAs("Plots/model0/I_times_alpha_components.png");

    std::cout << "\nDone! All plots saved to Plots/model0/:" << std::endl;
    std::cout << "  - dalitz_plot.png" << std::endl;
    std::cout << "  - alpha_components.png (3-panel: alpha_x, alpha_y, alpha_z)" << std::endl;
    std::cout << "  - alpha_abs.png (|alpha|)" << std::endl;
    std::cout << "  - vectorfield.png (with arrows)" << std::endl;
    std::cout << "  - I_times_alpha_abs.png" << std::endl;
    std::cout << "  - I_times_alpha_components.png (3-panel)" << std::endl;

    // Cleanup - just close file, let ROOT handle the rest
    file->Close();
}
