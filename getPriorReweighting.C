#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

// Truth (pT1, pT2) prior reweighting of the MC, following danjlis/dijet-unfolding (createResponse_*: the
// "PRIMER" pass and h_flatreweight_pt1pt2).
//
// Inputs: a data unfold done with the response matrix *without* the prior weight (the "primer" unfold),
// which contains both the unfolded data (hUnfolded2D_cent%d) and the MC truth used to build that
// response (hTrue2D%d), both symmetric in (pT1, pT2).
//
// Per centrality and per truth cell (i, j), with k = max(i, j) the leading-pT bin of the cell:
//   U_ij -> U_ij / sum_{cells with max = k} U     (only when perLeadingBin is true; otherwise / sum_all U)
//   T_ij -> T_ij / sum_{cells with max = k} T
//   w_ij = U_ij / T_ij, clamped to [wmin, wmax]
// With perLeadingBin (the reference's choice) each leading-pT row is normalized separately, so only the
// pT2 | pT1 shape (the xJ shape) of the MC prior is corrected, not its leading-jet spectrum.
// Cells with no unfolded or truth entries take the weight of the nearest filled cell in the same
// leading-pT row, walking from the diagonal (xJ = 1) down to low pT2 (as in the reference); cells
// still without a weight are set to 1.
//
// Weights are only derived inside the reco acceptance (leading truth bin >= minLeadBin, subleading truth
// bin >= minSubBin; defaults = measure tier pt_bins[10], pt_bins[4] -> 1-based bins 11, 5, which is now the
// reco selection for both data and MC in getDijets.C). Truth cells below
// the reco cuts are reached only through migrations, so the unfold there is barely constrained and the
// primer ratio is noise (e.g. it hit the wmax clamp at pT2 ~ 6 GeV, which then ran away with iterations).
// Those cells keep weight 1 and are excluded from the row normalizations.
void getPriorReweighting(const char *unfoldfile = "hists/hist-unfoldedData_primer.root",
						 const char *outfile = "hists/prior_reweight.root",
						 bool perLeadingBin = true, double wmin = 0.1, double wmax = 5.,
						 int minLeadBin = 11, int minSubBin = 5)
{
	TFile *f = TFile::Open(unfoldfile, "READ");
	if (!f || f->IsZombie())
	{
		std::cerr << "ERROR: cannot open " << unfoldfile << std::endl;
		return;
	}

	SetsPhenixStyle();
	gStyle->SetPalette(kBird);

	std::vector<TH2D *> hw;
	for (int ic = 0;; ic++)
	{
		TH2D *hU = (TH2D *)f->Get(Form("hUnfolded2D_cent%d", ic));
		TH2D *hT = (TH2D *)f->Get(Form("hTrue2D%d", ic));
		if (!hU || !hT)
			break;

		const int n = hU->GetNbinsX();
		TH2D *h = (TH2D *)hU->Clone(Form("h_prior_reweight_cent%d", ic));
		h->SetDirectory(nullptr);
		h->Reset();
		h->SetTitle(";#it{p}_{T,1}^{truth} [GeV];#it{p}_{T,2}^{truth} [GeV];prior weight");

		// normalizations: per leading-pT row k = max(i, j), or one overall sum
		std::vector<double> sumU(n + 1, 0.), sumT(n + 1, 0.);
		double totU = 0, totT = 0;
		for (int i = 1; i <= n; i++)
			for (int j = 1; j <= n; j++)
			{
				int k = std::max(i, j);
				if (k < minLeadBin || std::min(i, j) < minSubBin)
					continue;
				double u = hU->GetBinContent(i, j), t = hT->GetBinContent(i, j);
				if (u > 0)
				{
					sumU[k] += u;
					totU += u;
				}
				if (t > 0)
				{
					sumT[k] += t;
					totT += t;
				}
			}

		for (int i = 1; i <= n; i++)
			for (int j = 1; j <= n; j++)
			{
				int k = std::max(i, j);
				if (k < minLeadBin || std::min(i, j) < minSubBin)
					continue;
				double nu = perLeadingBin ? sumU[k] : totU;
				double nt = perLeadingBin ? sumT[k] : totT;
				double u = hU->GetBinContent(i, j), t = hT->GetBinContent(i, j);
				if (nu <= 0 || nt <= 0 || u <= 0 || t <= 0)
					continue;
				double w = (u / nu) / (t / nt);
				h->SetBinContent(i, j, std::min(std::max(w, wmin), wmax));
			}

		// fill empty cells from the nearest filled cell in the same leading-pT row (diagonal -> low pT2),
		// keeping the matrix symmetric; anything left over gets weight 1
		for (int k = 1; k <= n; k++)
		{
			double last = 0;
			for (int j = k; j >= 1; j--)
			{
				if (k < minLeadBin || j < minSubBin)
				{
					h->SetBinContent(k, j, 1.);
					h->SetBinContent(j, k, 1.);
					continue;
				}
				double w = h->GetBinContent(k, j);
				if (w <= 0)
					w = h->GetBinContent(j, k);
				if (w <= 0)
					w = last;
				else
					last = w;
				if (w <= 0)
					w = 1.;
				h->SetBinContent(k, j, w);
				h->SetBinContent(j, k, w);
			}
		}
		hw.push_back(h);

		TCanvas *c = new TCanvas(Form("c_prior_cent%d", ic), "", 700, 600);
		c->SetRightMargin(0.18);
		c->SetLogx();
		c->SetLogy();
		h->SetMinimum(wmin);
		h->SetMaximum(wmax);
		h->Draw("colz");
		TLegend *leg = new TLegend(.17, .78, .5, .92);
		leg->SetFillStyle(0);
		leg->AddEntry("", "#it{#bf{sPHENIX}} Simulation Internal", "");
		leg->AddEntry("", Form("Prior reweighting, cent %d", ic), "");
		leg->Draw();
		c->Print(Form("plots/prior_reweight_cent%d.pdf", ic));

		// ---- 1D views of the inputs to the weights, and the weights ----
		// The (pT1, pT2) histograms are symmetrized, so the 1D spectra use the lower triangle (pT1 >= pT2):
		// cell (i, j), i > j, holds U(i, j) + U(j, i) with errors added linearly (the mirror cells are the same
		// events), diagonal cells U(i, i) with error sqrt(2) e (as in projectDijets.C). Only cells inside the
		// acceptance used for the weights (i >= minLeadBin, j >= minSubBin) enter. Every spectrum is normalized
		// to unit area (per GeV), so U / T is the shape ratio the weights are built from.
		//   mode 0: pT2 in leading row k   mode 1: pT1, summed over pT2   mode 2: pT2, summed over pT1
		// With wgt, each cell is multiplied by its applied prior weight (the reweighted MC truth).
		auto lowerTri = [&](TH2D *h2, int mode, int k, TH2D *wgt, const char *name) -> TH1D *
		{
			TH1D *h1 = hU->ProjectionX(name);
			h1->SetDirectory(nullptr);
			h1->Reset();
			std::vector<double> c(n + 2, 0.), e2(n + 2, 0.);
			for (int i = minLeadBin; i <= n; i++)
				for (int j = minSubBin; j <= i; j++)
				{
					if (mode == 0 && i != k)
						continue;
					double w = wgt ? wgt->GetBinContent(i, j) : 1.;
					double e1 = h2->GetBinError(i, j), em = h2->GetBinError(j, i);
					double v = h2->GetBinContent(i, j) + (i != j ? h2->GetBinContent(j, i) : 0.);
					double e = (i != j) ? e1 + em : std::sqrt(2.) * e1;
					int b = (mode == 1) ? i : j;
					c[b] += w * v;
					e2[b] += w * w * e * e;
				}
			for (int b = 1; b <= n; b++)
			{
				h1->SetBinContent(b, c[b]);
				h1->SetBinError(b, std::sqrt(e2[b]));
			}
			if (h1->Integral() > 0)
				h1->Scale(1. / h1->Integral(), "width");
			return h1;
		};

		// spectra on top (unfolded data vs MC truth), ratio below: U / T as points, and the weight factor as a
		// line (row plots: the applied weight of each cell, after clamping and filling; summed plots: the
		// shape change of the MC truth from the applied weights, (T w) / T, both normalized)
		auto drawPanel = [&](TVirtualPad *p, TH1D *u, TH1D *t, TH1D *wl, const char *xtitle, int binLo, int binHi,
							 const std::vector<std::string> &labels, double ts, bool legend, double lx1 = 0.2)
		{
			p->cd();
			TPad *pt = new TPad(Form("%s_t", p->GetName()), "", 0, 0.38, 1, 1);
			TPad *pb = new TPad(Form("%s_b", p->GetName()), "", 0, 0, 1, 0.38);
			pt->SetBottomMargin(0.02);
			pt->SetTopMargin(0.05);
			pt->SetLeftMargin(0.17);
			pt->SetRightMargin(0.04);
			pt->SetLogx();
			pt->SetLogy();
			pb->SetTopMargin(0.02);
			pb->SetBottomMargin(0.34);
			pb->SetLeftMargin(0.17);
			pb->SetRightMargin(0.04);
			pb->SetLogx();
			pt->Draw();
			pb->Draw();

			pt->cd();
			u->GetXaxis()->SetRange(binLo, binHi);
			u->SetMarkerStyle(20);
			u->SetMarkerSize(0.8);
			u->SetMarkerColor(kBlack);
			u->SetLineColor(kBlack);
			t->SetMarkerStyle(24);
			t->SetMarkerSize(0.8);
			t->SetMarkerColor(kRed + 1);
			t->SetLineColor(kRed + 1);
			double ymax = std::max(u->GetMaximum(), t->GetMaximum()), ymin = 1e30;
			for (TH1D *hh : {u, t})
				for (int b = binLo; b <= binHi; b++)
					if (hh->GetBinContent(b) > 0)
						ymin = std::min(ymin, hh->GetBinContent(b));
			if (ymin > ymax)
				ymin = ymax / 10.;
			u->SetMaximum(ymax * std::pow(ymax / ymin, legend ? 1.3 : 0.7)); // headroom for the labels
			u->SetMinimum(ymin / 3.);
			u->SetTitle(Form(";;1/N dN/d%s [GeV^{-1}]", xtitle));
			u->GetXaxis()->SetLabelSize(0);
			u->GetYaxis()->SetTitleSize(ts);
			u->GetYaxis()->SetLabelSize(0.85 * ts);
			u->GetYaxis()->SetTitleOffset(1.25);
			u->Draw("E1");
			t->Draw("E1 SAME");
			TLegend *l = new TLegend(lx1, legend ? .55 : .75, .95, .93);
			l->SetFillStyle(0);
			l->SetTextSize(0.9 * ts);
			for (auto &s : labels)
				l->AddEntry("", s.c_str(), "");
			if (legend)
			{
				l->AddEntry(u, "Unfolded data (primer)", "lep");
				l->AddEntry(t, "MC truth (response)", "lep");
			}
			l->Draw();

			pb->cd();
			TH1D *r = (TH1D *)u->Clone(Form("%s_ratio", u->GetName()));
			r->SetDirectory(nullptr);
			r->Divide(t);
			double rmax = 1.5;
			for (int b = binLo; b <= binHi; b++)
			{
				rmax = std::max(rmax, r->GetBinContent(b) + r->GetBinError(b));
				rmax = std::max(rmax, wl->GetBinContent(b));
			}
			r->SetMinimum(0);
			r->SetMaximum(std::min(1.15 * rmax, 1.4 * wmax));
			r->SetTitle(Form(";%s [GeV];weight", xtitle));
			r->GetXaxis()->SetLabelSize(0.85 * ts * 0.62 / 0.38);
			r->GetXaxis()->SetTitleSize(ts * 0.62 / 0.38);
			r->GetXaxis()->SetTitleOffset(0.95);
			r->GetXaxis()->SetMoreLogLabels();
			r->GetYaxis()->SetLabelSize(0.85 * ts * 0.62 / 0.38);
			r->GetYaxis()->SetTitleSize(ts * 0.62 / 0.38);
			r->GetYaxis()->SetTitleOffset(1.25 * 0.38 / 0.62);
			r->GetYaxis()->SetNdivisions(505);
			r->Draw("E1");
			wl->GetXaxis()->SetRange(binLo, binHi);
			wl->SetLineColor(kBlue + 1);
			wl->SetLineWidth(2);
			wl->Draw("HIST ][ SAME");
			TLine *l1 = new TLine(u->GetXaxis()->GetBinLowEdge(binLo), 1, u->GetXaxis()->GetBinUpEdge(binHi), 1);
			l1->SetLineStyle(2);
			l1->Draw();
			if (legend)
			{
				TLegend *lr = new TLegend(.2, .72, .95, .96);
				lr->SetFillStyle(0);
				lr->SetNColumns(2);
				lr->SetTextSize(0.85 * ts * 0.62 / 0.38);
				lr->AddEntry(r, "Data / MC", "lep");
				lr->AddEntry(wl, "applied weight", "l");
				lr->Draw();
			}
		};

		const char *pt1t = "#it{p}_{T,1}^{truth}", *pt2t = "#it{p}_{T,2}^{truth}";

		// per leading-pT row: pT2 shapes of U and T (normalized within the row, as the weights are) and the
		// applied weight vs pT2
		const int nRows = n - minLeadBin + 1;
		if (nRows > 0)
		{
			const int nCol = 3, nRow = (nRows + nCol - 1) / nCol;
			TCanvas *c1 = new TCanvas(Form("c_prior1D_cent%d", ic), "", 1200, 420 * nRow);
			c1->Divide(nCol, nRow, 0.001, 0.001);
			for (int k = minLeadBin; k <= n; k++)
			{
				TH1D *u = lowerTri(hU, 0, k, nullptr, Form("h_priorU_cent%d_lead%d", ic, k));
				TH1D *t = lowerTri(hT, 0, k, nullptr, Form("h_priorT_cent%d_lead%d", ic, k));
				TH1D *wl = (TH1D *)u->Clone(Form("h_priorW_cent%d_lead%d", ic, k));
				wl->SetDirectory(nullptr);
				wl->Reset();
				for (int j = minSubBin; j <= k; j++)
					wl->SetBinContent(j, h->GetBinContent(k, j));
				std::vector<std::string> lab;
				if (k == minLeadBin)
					lab.push_back(Form("#it{#bf{sPHENIX}} Internal, cent %d", ic));
				lab.push_back(Form("%.1f < %s < %.1f GeV", h->GetXaxis()->GetBinLowEdge(k), pt1t, h->GetXaxis()->GetBinUpEdge(k)));
				drawPanel(c1->cd(k - minLeadBin + 1), u, t, wl, pt2t, minSubBin, k, lab, 0.06, k == minLeadBin);
			}
			c1->Print(Form("plots/prior_reweight_1D_cent%d.pdf", ic));

			// pT1 summed over pT2, and pT2 summed over pT1
			TCanvas *c2 = new TCanvas(Form("c_prior1Dsum_cent%d", ic), "", 1100, 550);
			c2->Divide(2, 1, 0.001, 0.001);
			for (int mode = 1; mode <= 2; mode++)
			{
				TH1D *u = lowerTri(hU, mode, 0, nullptr, Form("h_priorU_cent%d_mode%d", ic, mode));
				TH1D *t = lowerTri(hT, mode, 0, nullptr, Form("h_priorT_cent%d_mode%d", ic, mode));
				TH1D *tw = lowerTri(hT, mode, 0, h, Form("h_priorTW_cent%d_mode%d", ic, mode));
				tw->Divide(t);
				for (int b = 1; b <= n; b++)
					tw->SetBinError(b, 0);
				std::vector<std::string> lab = {Form("#it{#bf{sPHENIX}} Internal, cent %d", ic),
												mode == 1 ? Form("%s > %.1f GeV (all %s)", pt2t, h->GetYaxis()->GetBinLowEdge(minSubBin), pt2t)
														  : Form("%s > %.1f GeV (all %s)", pt1t, h->GetXaxis()->GetBinLowEdge(minLeadBin), pt1t)};
				drawPanel(c2->cd(mode), u, t, tw, mode == 1 ? pt1t : pt2t, mode == 1 ? minLeadBin : minSubBin, n, lab, 0.05, true, 0.45);
			}
			c2->Print(Form("plots/prior_reweight_1D_sum_cent%d.pdf", ic));
		}
	}
	f->Close();

	if (hw.empty())
	{
		std::cerr << "ERROR: no hUnfolded2D_cent%d / hTrue2D%d found in " << unfoldfile << std::endl;
		return;
	}

	TFile *fout = new TFile(outfile, "RECREATE");
	for (auto *h : hw)
		h->Write();
	fout->Close();
	std::cout << "wrote " << hw.size() << " prior weight maps to " << outfile << std::endl;
}
