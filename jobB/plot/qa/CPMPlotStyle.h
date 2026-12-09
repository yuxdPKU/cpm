#ifndef CPM_PLOT_STYLE_H
#define CPM_PLOT_STYLE_H

#include <TH1.h>
#include <TLegend.h>
#include <TPad.h>

namespace cpm_plot_style
{
inline void Pad(bool annotations = false, bool palette = false)
{
  gPad->SetLeftMargin(.16);
  gPad->SetRightMargin(palette ? .18 : .055);
  gPad->SetBottomMargin(.17);
  gPad->SetTopMargin(annotations ? .31 : .10);
  gPad->SetTicks(1, 1);
  gPad->SetFrameLineWidth(2);
}

inline void Axes(TH1& histogram)
{
  for (auto* axis : {histogram.GetXaxis(), histogram.GetYaxis(), histogram.GetZaxis()})
  {
    axis->SetLabelFont(42);
    axis->SetTitleFont(42);
    axis->SetLabelSize(.036);
    axis->SetTitleSize(.043);
    axis->CenterTitle();
  }
  histogram.GetXaxis()->SetTitleOffset(1.15);
  histogram.GetYaxis()->SetTitleOffset(1.65);
  histogram.GetZaxis()->SetTitleOffset(1.2);
}

inline void Legend(TLegend& legend)
{
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextFont(42);
  legend.SetTextSize(.028);
  legend.SetMargin(.18);
}
}  // namespace cpm_plot_style
#endif
