#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "Parameters.h"
#include "jinpingStyle.h"

#include "TCanvas.h"
#include "TColor.h"
#include "TEllipse.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2Poly.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "TString.h"
#include "TTree.h"

// Fractional color scale: -0.40 to 0.40 displays -40% to +40%.
const double DeviationMin = -0.40, DeviationMax = 0.40;
const double PhiXOffset = 0.05; // Spacing between phi curves at each PMT.

void DrawPDE(const std::filesystem::path &measPath,
             const std::filesystem::path &caliPath,
             const std::filesystem::path &outputDirectory) {
  TFile cali(caliPath.c_str()), meas(measPath.c_str());
  auto *ct = cali.Get<TTree>("Calibration");
  auto *mt = meas.Get<TTree>("Measurement");
  if (!ct || !mt) throw std::runtime_error("Cannot read Calibration or Measurement tree");

  std::map<int, double> calibration;
  ct->SetEstimate(ct->GetEntries() + 1);
  if (ct->Draw("Theta:RelativePDE", "", "goff") <= 0)
    throw std::runtime_error("No calibration ratios found");
  for (Long64_t i = 0; i < ct->GetSelectedRows(); ++i)
    calibration[int(ct->GetV1()[i])] = ct->GetV2()[i];

  struct Point { int phi, theta; double ratio; };
  std::vector<Point> points;
  std::set<int> angles;
  double mean = 0;
  mt->SetEstimate(mt->GetEntries() + 1);
  if (mt->Draw("Phi:Theta:RelativePDE", "", "goff") <= 0)
    throw std::runtime_error("No measurement ratios found");
  for (Long64_t i = 0; i < mt->GetSelectedRows(); ++i) {
    const int phi = mt->GetV1()[i], theta = mt->GetV2()[i];
    const auto angle = std::find(parameters::kPhiAngles.begin(), parameters::kPhiAngles.end(), phi);
    if (angle == parameters::kPhiAngles.end() ||
        !parameters::kPhiReady[angle - parameters::kPhiAngles.begin()]) continue;
    const double ratio = mt->GetV3()[i] / calibration[theta];
    if (theta < 0 || theta > 90 || theta % 10 != 0 || phi < 0 || phi >= 360 || !std::isfinite(ratio) || ratio <= 0) {
      throw std::runtime_error("Invalid ratio or missing calibration for theta=" + std::to_string(theta));
    }
    points.push_back({phi, theta, ratio});
    angles.insert(phi);
    mean += ratio;
  }
  if (points.empty()) throw std::runtime_error("No measurement points at ready phi angles");
  mean /= points.size(); // Equal weight per ready measurement point.

  jinpingStyle();
  double stops[] = {0, .5, 1}, red[] = {.15, 1, .75};
  double green[] = {.35, 1, .15}, blue[] = {.75, 1, .15};
  TColor::CreateGradientColorTable(3, stops, red, green, blue, 255);
  gStyle->SetNumberContours(255);

  // Each canvas owns its plotted objects.
  auto *canvas = new TCanvas("pde_canvas", "PDE", 1100, 1085);
  canvas->SetLeftMargin(.08); canvas->SetRightMargin(.19);
  canvas->SetBottomMargin(.13); canvas->SetTopMargin(.13);
  canvas->SetCanvasSize(1100, 1100 * (.73 / .74));
  auto *map = new TH2Poly("pde_deviation", ";;;Deviation [%]", -1.18, 1.18, -1.18, 1.18);
  map->SetDirectory(nullptr); map->SetBit(TObject::kCanDelete); map->SetStats(false);
  for (auto *axis : {map->GetXaxis(), map->GetYaxis(), map->GetZaxis()}) {
    axis->SetTitleSize(.032); axis->SetLabelSize(.028); axis->SetTitleOffset(1.25);
  }
  for (auto *axis : {map->GetXaxis(), map->GetYaxis()}) {
    axis->SetTitle(""); axis->SetLabelSize(0); axis->SetTickLength(0);
  }

  const double radians = std::acos(-1.) / 180;
  // Wider end bands for PMT10 (center) and PMT01 (rim).
  const double thetaEdges[] = {0, 7.5, 15, 25, 35, 45, 55, 65, 75, 82.5, 90};
  std::vector<int> phis(angles.begin(), angles.end());
  // Preserve every configured sector, including angles that are not ready.
  std::vector<int> sectorAngles(parameters::kPhiAngles.begin(), parameters::kPhiAngles.end());
  std::sort(sectorAngles.begin(), sectorAngles.end());
  for (const auto &p : points) {
    const int i = std::lower_bound(sectorAngles.begin(), sectorAngles.end(), p.phi) - sectorAngles.begin();
    const double previous = i ? sectorAngles[i - 1] : sectorAngles.back() - 360.;
    const double next = i + 1 < int(sectorAngles.size()) ? sectorAngles[i + 1] : sectorAngles.front() + 360.;
    const double low = (previous + p.phi) / 2, high = (next + p.phi) / 2;
    // PMT01: theta=90; PMT09: theta=10; PMT10: theta=0.
    const int band = p.theta / 10;
    const double inner = thetaEdges[band] / 90;
    const double outer = thetaEdges[band + 1] / 90;
    std::vector<double> x, y;
    const int steps = std::max(2, int(std::ceil(high - low)));
    for (int edge = 0; edge < 2; ++edge)
      for (int j = 0; j <= steps; ++j) {
        const double a = (edge ? high - (high - low) * j / steps
                               : low + (high - low) * j / steps) * radians;
        x.push_back((edge ? inner : outer) * std::cos(a));
        y.push_back((edge ? inner : outer) * std::sin(a));
      }
    const double deviation = 100 * (p.ratio / mean - 1);
    map->SetBinContent(map->AddBin(x.size(), x.data(), y.data()), deviation);
  }
  map->SetMinimum(100 * DeviationMin); map->SetMaximum(100 * DeviationMax);
  map->Draw("AXIS");
  TEllipse disk(0, 0, 1, 1);
  disk.SetFillColor(kGray); disk.SetLineColor(kGray); disk.DrawClone("same");
  map->Draw("COLZ SAME");
  TLatex label;
  label.SetTextFont(132); label.SetTextSize(.024);
  TEllipse rim(0, 0, 1, 1);
  rim.SetFillStyle(0); rim.SetLineColor(kGray + 2); rim.DrawClone("same");
  label.SetTextAlign(12);
  for (int theta : {30, 60, 90}) {
    const int band = theta / 10;
    const double middle = (thetaEdges[band] + thetaEdges[band + 1]) / 180;
    label.DrawLatex(.02, middle, Form("#theta=%d#circ", theta));
  }
  label.SetTextSize(.027); label.SetTextAlign(22);
  for (int phi : sectorAngles) {
    const double a = phi * radians;
    TLine spoke(0, 0, std::cos(a), std::sin(a));
    spoke.SetLineStyle(3); spoke.SetLineColor(kGray + 2); spoke.DrawClone("same");
    label.DrawLatex(1.09 * std::cos(a), 1.09 * std::sin(a), Form("%d#circ", phi));
  }
  canvas->Modified(); canvas->Update();

  auto *lines = new TCanvas("pde_phi_canvas", "PDE by phi", 1100, 750);
  lines->SetLeftMargin(.14); lines->SetRightMargin(.25);
  lines->SetBottomMargin(.15); lines->SetTopMargin(.08);
  auto *curves = new TMultiGraph("pde_phi_curves", ";Channel Id;Relative deviation [%]");
  curves->SetBit(TObject::kCanDelete);
  auto *legend = new TLegend(.77, .40, .98, .90);
  legend->SetBit(TObject::kCanDelete);
  legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextSize(.030);
  const int colors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2,
                        kMagenta + 1, kOrange + 7, kCyan + 2, kViolet + 1};
  for (int i = 0; i < int(phis.size()); ++i) {
    std::map<int, double> values;
    for (const auto &p : points)
      if (p.phi == phis[i]) values[(100 - p.theta) / 10] = 100 * (p.ratio / mean - 1);
    auto *graph = new TGraph();
    graph->SetName(Form("pde_phi_%03d", phis[i]));
    for (const auto &value : values)
      graph->SetPoint(graph->GetN(), value.first + (i - (phis.size() - 1) / 2.) * PhiXOffset,
                      value.second);
    graph->SetLineColor(colors[i % 8]); graph->SetMarkerColor(colors[i % 8]);
    graph->SetLineWidth(2); graph->SetLineStyle(1 + i / 4);
    graph->SetMarkerStyle(20 + i % 10); graph->SetMarkerSize(1.1);
    curves->Add(graph, "P");
    legend->AddEntry(graph, Form("#phi = %03d#circ", phis[i]), "p");
  }
  curves->SetMinimum(100 * DeviationMin); curves->SetMaximum(100 * DeviationMax);
  curves->Draw("A");
  curves->GetXaxis()->SetLimits(.5, 10.5);
  curves->GetXaxis()->SetNdivisions(10);
  legend->Draw();
  lines->Modified(); lines->Update();
  const std::string extension = "." + std::string(parameters::kPlotFormat);
  canvas->SaveAs((outputDirectory / ("g2PDE" + extension)).c_str());
  lines->SaveAs((outputDirectory / ("g1PDE" + extension)).c_str());
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "Usage: ./bin/DrawPDE <Meas_dataset> <Cali_dataset>\n");
    return 1;
  }
  try {
    const std::filesystem::path measurement = argv[1], calibration = argv[2];
    for (const auto &dataset : {measurement, calibration})
      if (dataset.empty() || dataset != dataset.filename() || dataset == "." || dataset == "..")
        throw std::runtime_error("Provide dataset names, e.g. Meas_20261111 Cali_20261115");
    const std::filesystem::path output = "data_out/figures";
    if (!std::filesystem::is_directory(output))
      throw std::runtime_error("Create data_out/figures before running DrawPDE");
    gROOT->SetBatch(kTRUE);
    DrawPDE(std::filesystem::path("data_out") / measurement / "PDE/CalRatio.root",
            std::filesystem::path("data_out") / calibration / "PDE/CalRatio.root",
            output);
  } catch (const std::exception &error) {
    std::fprintf(stderr, "DrawPDE failed: %s\n", error.what());
    return 1;
  }
  return 0;
}
