#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

// Half closure repeated over random A/B splits of the MC (runmcsplitall.sh + runsplitclosure.sh), to tell a
// statistical non-closure from a systematic one.
// For each split s, centrality and pT1 slice: R_s(xJ) = unfolded B / truth B, both normalized per slice.
// Plotted per pT1 slice (one pad per centrality): every split as a thin line, the mean over splits with the
// split-to-split RMS as a band, and the nominal alternating split (i % 2, from runsysunfold.sh) as points.
//   - statistical: the splits scatter on both sides of 1, their mean is close to 1, and the nominal split's
//     deviation is inside the spread;
//   - systematic: every split deviates the same way, the mean stays away from 1 by more than the spread allows.
// The splits share one MC sample, so they are not independent: the RMS is the spread expected for a single
// split, but RMS / sqrt(N) is not the uncertainty of the mean (it underestimates it). The mean is quoted against
// the RMS (how many single-split sigmas it sits from 1) rather than as a significance.
// The stat error of each split's ratio is the relative error of the unfolded B only (truth B is the same events,
// strongly correlated with it, so a naive Divide would double count). It includes the response-matrix toys when
// unfoldClosure.C ran with nToys > 1 (the default). Expect the RMS to be somewhat larger than it even so: the
// splits also fluctuate truth B, which the per-split error does not cover.
// Inputs: hists/projections_unfoldMC_Half_split<s>_iter<iter>.root, s = 0 .. nsplit-1, and optionally the nominal
// hists/projections_unfoldMC_Half_iter<iter>.root.
// Outputs: plots/halfclosure_splits_pt%d.pdf, hists/halfclosure_splits_iter%d.root (mean / rms per cent, pt),
// and a per-bin table on stdout.
void drawSplitClosure(int iter = 3, int nsplit = 10)
{
	SetsPhenixStyle();
	TH1::SetDefaultSumw2();
	std::string cent_str[] = {"0-20%", "20-40%", "40-60%", "60-80%"};

	auto slice = [](TFile *f, const char *hname, int ipt, const char *name) -> TH1D *
	{
		TH2F *h2 = (TH2F *)f->Get(hname);
		if (!h2)
			return nullptr;
		TH1D *h = h2->ProjectionX(name, ipt + 1, ipt + 1);
		h->SetDirectory(nullptr);
		if (h->Integral() > 0)
			h->Scale(1. / h->Integral(), "width");
		return h;
	};
	// unfolded / truth, error = relative error of the unfolded only
	auto closureRatio = [&](TFile *f, int ic, int ipt, const char *name) -> TH1D *
	{
		TH1D *u = slice(f, Form("h_xjunfold_%d", ic), ipt, Form("%s_u", name));
		TH1D *t = slice(f, Form("h_xjtrue_%d", ic), ipt, Form("%s_t", name));
		if (!u || !t)
			return nullptr;
		TH1D *r = (TH1D *)u->Clone(name);
		r->SetDirectory(nullptr);
		for (int b = 1; b <= r->GetNbinsX(); b++)
		{
			double tv = t->GetBinContent(b), uv = u->GetBinContent(b);
			r->SetBinContent(b, tv > 0 ? uv / tv : 0.);
			r->SetBinError(b, tv > 0 ? u->GetBinError(b) / tv : 0.);
		}
		delete u;
		delete t;
		return r;
	};

	std::vector<TFile *> fs;
	for (int s = 0; s < nsplit; s++)
	{
		TString fn = Form("hists/projections_unfoldMC_Half_split%d_iter%d.root", s, iter);
		TFile *f = TFile::Open(fn, "READ");
		if (!f || f->IsZombie())
		{
			std::cerr << "WARNING: missing " << fn << ", skipped" << std::endl;
			continue;
		}
		fs.push_back(f);
	}
	if (fs.size() < 2)
	{
		std::cerr << "ERROR: need at least 2 split projections" << std::endl;
		return;
	}
	const int ns = fs.size();
	TFile *fnom = TFile::Open(Form("hists/projections_unfoldMC_Half_iter%d.root", iter), "READ");
	if (fnom && fnom->IsZombie())
		fnom = nullptr;

	TH2F *href = (TH2F *)fs[0]->Get("h_xjunfold_0");
	const int nfinal = href->GetNbinsY();
	int ncent = 0;
	while (fs[0]->Get(Form("h_xjunfold_%d", ncent)))
		ncent++;

	TFile *fout = new TFile(Form("hists/halfclosure_splits_iter%d.root", iter), "RECREATE");
	int colors[] = {kRed - 7, kBlue - 7, kGreen - 6, kOrange + 1, kViolet - 4, kCyan + 1, kPink + 1, kAzure + 6,
					kSpring - 5, kYellow + 2};

	printf("\nhalf closure over %d random splits, iteration %d: unfold/truth per xJ bin\n", ns, iter);
	printf("columns: mean over splits, RMS over splits, mean stat error of one split, (mean-1)/RMS, nominal split\n");
	for (int ipt = 0; ipt < nfinal; ipt++)
	{
		TCanvas *c = new TCanvas(Form("c_split_pt%d", ipt), "", 1100, 900);
		c->Divide(2, (ncent + 1) / 2, 0.001, 0.001);
		for (int ic = 0; ic < ncent; ic++)
		{
			std::vector<TH1D *> r(ns);
			for (int s = 0; s < ns; s++)
				r[s] = closureRatio(fs[s], ic, ipt, Form("h_ratio_split%d_cent%d_pt%d", s, ic, ipt));
			TH1D *hmean = (TH1D *)r[0]->Clone(Form("h_split_mean_cent%d_pt%d", ic, ipt));
			TH1D *hrms = (TH1D *)r[0]->Clone(Form("h_split_rms_cent%d_pt%d", ic, ipt));
			TH1D *hstat = (TH1D *)r[0]->Clone(Form("h_split_stat_cent%d_pt%d", ic, ipt));
			for (TH1D *h : {hmean, hrms, hstat})
			{
				h->SetDirectory(nullptr);
				h->Reset();
			}
			const int nx = hmean->GetNbinsX();
			for (int b = 1; b <= nx; b++)
			{
				double sum = 0, sum2 = 0, se = 0;
				for (int s = 0; s < ns; s++)
				{
					double v = r[s]->GetBinContent(b);
					sum += v;
					sum2 += v * v;
					se += r[s]->GetBinError(b);
				}
				double m = sum / ns, var = (sum2 - ns * m * m) / (ns - 1);
				double rms = var > 0 ? std::sqrt(var) : 0;
				hmean->SetBinContent(b, m);
				hmean->SetBinError(b, rms); // band = single-split spread
				hrms->SetBinContent(b, rms);
				hstat->SetBinContent(b, se / ns);
			}
			TH1D *rnom = fnom ? closureRatio(fnom, ic, ipt, Form("h_ratio_nominal_cent%d_pt%d", ic, ipt)) : nullptr;

			printf("\n%s, %.1f < pT1 < %.1f GeV\n", cent_str[ic].c_str(), href->GetYaxis()->GetBinLowEdge(ipt + 1), href->GetYaxis()->GetBinUpEdge(ipt + 1));
			printf("  xJ bin        mean    RMS    stat  (m-1)/RMS  nominal\n");
			for (int b = 1; b <= nx; b++)
			{
				double rms = hrms->GetBinContent(b);
				printf("  %.3f-%.3f  %6.3f  %5.3f  %5.3f  %8.2f", hmean->GetXaxis()->GetBinLowEdge(b), hmean->GetXaxis()->GetBinUpEdge(b),
					   hmean->GetBinContent(b), rms, hstat->GetBinContent(b), rms > 0 ? (hmean->GetBinContent(b) - 1) / rms : 0.);
				if (rnom)
					printf("  %6.3f", rnom->GetBinContent(b));
				printf("\n");
			}

			TVirtualPad *p = c->cd(ic + 1);
			p->SetLeftMargin(0.15);
			p->SetBottomMargin(0.14);
			p->SetTopMargin(0.05);
			p->SetRightMargin(0.04);
			TH1D *band = (TH1D *)hmean->Clone(Form("h_band_cent%d_pt%d", ic, ipt));
			band->SetDirectory(nullptr);
			band->SetFillColorAlpha(kGray + 1, 0.5);
			band->SetLineColor(kGray + 1);
			band->SetMarkerSize(0);
			band->SetMinimum(0.7);
			band->SetMaximum(1.4);
			band->SetTitle(";x_{J};Unfold / Truth (half B)");
			band->GetXaxis()->SetTitleSize(0.055);
			band->GetXaxis()->SetLabelSize(0.05);
			band->GetYaxis()->SetTitleSize(0.055);
			band->GetYaxis()->SetLabelSize(0.05);
			band->GetYaxis()->SetTitleOffset(1.25);
			band->GetYaxis()->SetNdivisions(505);
			band->Draw("E2");
			for (int s = 0; s < ns; s++)
			{
				r[s]->SetLineColor(colors[s % 10]);
				r[s]->SetLineWidth(1);
				r[s]->Draw("HIST ][ SAME");
			}
			TH1D *hmeanLine = (TH1D *)hmean->Clone(Form("h_meanline_cent%d_pt%d", ic, ipt));
			hmeanLine->SetDirectory(nullptr);
			hmeanLine->SetLineColor(kBlack);
			hmeanLine->SetLineWidth(3);
			hmeanLine->Draw("HIST ][ SAME");
			if (rnom)
			{
				rnom->SetMarkerStyle(20);
				rnom->SetMarkerSize(0.9);
				rnom->SetMarkerColor(kRed + 1);
				rnom->SetLineColor(kRed + 1);
				rnom->Draw("E1 X0 SAME");
			}
			TLine *l1 = new TLine(band->GetXaxis()->GetXmin(), 1, band->GetXaxis()->GetXmax(), 1);
			l1->SetLineStyle(2);
			l1->Draw();

			TLegend *leg = new TLegend(.19, .66, .6, .93);
			leg->SetFillStyle(0);
			leg->SetTextSize(0.045);
			if (ic == 0)
				leg->AddEntry("", "#it{#bf{sPHENIX}} Simulation Internal", "");
			leg->AddEntry("", Form("%s, %.1f < p_{T,1} < %.1f GeV", cent_str[ic].c_str(), href->GetYaxis()->GetBinLowEdge(ipt + 1), href->GetYaxis()->GetBinUpEdge(ipt + 1)), "");
			leg->AddEntry("", Form("%d iterations", iter), "");
			leg->Draw();
			if (ic == 0)
			{
				TLegend *leg2 = new TLegend(.55, .17, .95, .42);
				leg2->SetFillStyle(0);
				leg2->SetTextSize(0.04);
				leg2->AddEntry(r[0], Form("%d random splits", ns), "l");
				leg2->AddEntry(hmeanLine, "mean", "l");
				leg2->AddEntry(band, "#pm RMS (one split)", "f");
				if (rnom)
					leg2->AddEntry(rnom, "nominal split (i%2)", "ep");
				leg2->Draw();
			}

			fout->cd();
			hmean->Write();
			hrms->Write();
			hstat->Write();
		}
		c->Print(Form("plots/halfclosure_splits_pt%d.pdf", ipt));
	}
	fout->Close();
}
