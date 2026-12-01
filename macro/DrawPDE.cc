// Edit these paths (relative to the project root), then run: root DrawPDE.cc

const char *CaliPath = "data_out/Cali_20261111/CalRatio.root";
const char *MeasPath = "data_out/Meas_20261111/CalRatio.root";

// Color scale: -0.08 to 0.08 displays -8% to +8%.
const double DeviationMin = -0.08, DeviationMax = 0.08;
const double PhiXOffset = 0.05; // Spacing between phi curves at each PMT.

void DrawPDE() {
  const auto project = std::filesystem::absolute(__FILE__).parent_path().parent_path();
  TFile cali((project / CaliPath).c_str()), meas((project / MeasPath).c_str());
  auto *ct = cali.Get<TTree>("Calibration");
  auto *mt = meas.Get<TTree>("Measurement");
  if (!ct || !mt) { Error("DrawPDE", "Cannot read Calibration or Measurement tree"); return; }

  std::map<int, double> calibration;
  ct->SetEstimate(ct->GetEntries() + 1);
  if (ct->Draw("PMT:RelativeRatio", "", "goff") <= 0) return;
  for (Long64_t i = 0; i < ct->GetSelectedRows(); ++i)
    calibration[int(ct->GetV1()[i])] = ct->GetV2()[i];

  struct Point { int phi, pmt; double ratio; };
  std::vector<Point> points;
  std::set<int> angles;
  double mean = 0;
  mt->SetEstimate(mt->GetEntries() + 1);
  if (mt->Draw("Phi:PMT:RelativeRatio", "", "goff") <= 0) return;
  for (Long64_t i = 0; i < mt->GetSelectedRows(); ++i) {
    const int phi = mt->GetV1()[i], pmt = mt->GetV2()[i];
    const double ratio = mt->GetV3()[i] / calibration[pmt];
    if (pmt < 1 || pmt > 10 || phi < 0 || phi >= 360 || !std::isfinite(ratio) || ratio <= 0) {
      Error("DrawPDE", "Invalid ratio or missing calibration for PMT%02d", pmt); return;
    }
    points.push_back({phi, pmt, ratio});
    angles.insert(phi);
    mean += ratio;
  }
  mean /= points.size(); // Equal weight per recorded point.

  if (!gROOT->GetGlobalFunction("jinpingStyle")) {
    gInterpreter->AddIncludePath((project / "include").c_str());
    gROOT->LoadMacro((project / "src/jinpingStyle.cc").c_str());
  }
  gROOT->ProcessLine("jinpingStyle();");
  double stops[] = {0, .5, 1}, red[] = {.15, 1, .75};
  double green[] = {.35, 1, .15}, blue[] = {.75, 1, .15};
  TColor::CreateGradientColorTable(3, stops, red, green, blue, 255);
  gStyle->SetNumberContours(255);

  // Canvas owns the histogram; both remain visible after the macro returns.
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
  for (const auto &p : points) {
    const int i = std::lower_bound(phis.begin(), phis.end(), p.phi) - phis.begin();
    const double previous = i ? phis[i - 1] : phis.back() - 360.;
    const double next = i + 1 < int(phis.size()) ? phis[i + 1] : phis.front() + 360.;
    const double low = (previous + p.phi) / 2, high = (next + p.phi) / 2;
    // PMT01: theta=90; PMT09: theta=10; PMT10: theta=0.
    const int band = 10 - p.pmt;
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
  for (int phi : phis) {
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
      if (p.phi == phis[i]) values[p.pmt] = 100 * (p.ratio / mean - 1);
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
}
