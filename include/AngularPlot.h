#pragma once
#include <filesystem>
#include <string>
#include <vector>

namespace angular_plot {
struct Point { int phi, theta; double value, error = 0; };
// Fixed configured sectors preserve missing angles. Uses jinpingStyle and kPlotFormat.
// The output directory must already exist.
void draw(const std::vector<Point> &points, const std::filesystem::path &directory,
          const std::string &name, const std::string &axisTitle,
          double minimum, double maximum, double phiXOffset);
} // namespace angular_plot
