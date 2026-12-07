#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

// Systematic uncertainties (JES, JER, prior, number of iterations) on the unfolded xJ distributions.
// Inputs (from rununfolddata.sh and runsysunfold.sh at the same iteration):
//   hists/projections_unfold_iter<iter>.root            nominal
//   hists/projections_unfold_<tag>_iter<iter>.root      tag = posJES, negJES, posJER, negJER, noPrior
//   (noPrior = unfolded with the response without the pT1-pT2 prior reweighting, i.e. the primer pass)
//   hists/projections_unfold_iter<iter+-1>.root          iteration variation (nominal response, iter +- 1)
// Each pT1 slice is normalized to a unit-integral xJ density. Per bin, the relative deviation of each
// variation from nominal is (var - nom) / nom; the JES (JER) systematic is the larger |deviation| of its
// up/down pair, the prior systematic is the (one-sided) |deviation| of noPrior, the iteration systematic is
// the larger |deviation| of iter + 1 and iter - 1, and the total is JES (+) JER (+) prior (+) iter in quadrature.
// Output: plots/sys_pt<ipt>_cent<ic>.pdf (xJ with variations on top, variation/nominal below) and
// hists/sys_iter<iter>.root with the relative uncertainties h_sys_{JES,JER,prior,iter,total}_cent<ic> (xJ vs pT1).
// Ratio to the reference (peripheral) class refCent: the same systematics evaluated on the ratio itself (each
// variation's central / peripheral vs the nominal one, so shifts common to both classes cancel, as in
// drawFinalXJ.C). Breakdown plots plots/sys_ratio_breakdown_pt<ipt>_cent<ic>.pdf show the relative
// uncertainty of each source, the total, and the statistical uncertainty of the ratio; the histograms are
// h_sysratio_{JES,JER,prior,iter,total,stat}_cent<ic> in the same output file.
void drawSys(int iter = 3, int refCent = 3)
{
	SetsPhenixStyle();
	TH1::SetDefaultSumw2();

	const int ncent = 4;
	std::string cent_str[ncent] = {"0-20%", "20-40%", "40-60%", "60-80%"};
	const int nvar = 7;
	const char *tags[nvar] = {"posJES", "negJES", "posJER", "negJER", "noPrior", "iterUp", "iterDown"};
	// std::string, not Form(): Form() reuses one buffer, so its pointers would be overwritten by later calls
	std::string labels[nvar] = {"JES up", "JES down", "JER up", "JER down", "No prior reweight",
								std::to_string(iter + 1) + " iterations", std::to_string(iter - 1) + " iterations"};
	// drawn as lines: one color per source, solid = up (or the one-sided variation), dashed = down
	int colors[nvar] = {kRed + 1, kRed + 1, kGreen + 2, kGreen + 2, kOrange + 7, kAzure + 1, kAzure + 1};
	int lstyles[nvar] = {1, 2, 1, 2, 1, 1, 2};

	TFile *fnom = TFile::Open(Form("hists/projections_unfold_iter%d.root", iter), "READ");
	if (!fnom || fnom->IsZombie())
	{
		std::cerr << "ERROR: cannot open nominal hists/projections_unfold_iter" << iter << ".root" << std::endl;
		return;
	}
	// iterUp / iterDown are the nominal unfold at iter +- 1 (from rununfolddata.sh); the others come from
	// runsysunfold.sh. If iter - 1 < 1 there is no iterDown: it is replaced by the nominal (zero deviation),
	// so the iteration systematic is the one-sided iter + 1 deviation.
	TFile *fvar[nvar];
	for (int v = 0; v < nvar; v++)
	{
		TString fname;
		if (TString(tags[v]) == "iterUp")
			fname = Form("hists/projections_unfold_iter%d.root", iter + 1);
		else if (TString(tags[v]) == "iterDown")
			fname = iter > 1 ? Form("hists/projections_unfold_iter%d.root", iter - 1) : Form("hists/projections_unfold_iter%d.root", iter);
		else
			fname = Form("hists/projections_unfold_%s_iter%d.root", tags[v], iter);
		if (TString(tags[v]) == "iterDown" && iter <= 1)
			std::cout << "WARNING: iter = " << iter << ", no iter - 1 unfold; iteration systematic is one-sided (iter + 1)" << std::endl;
		fvar[v] = TFile::Open(fname, "READ");
		if (!fvar[v] || fvar[v]->IsZombie())
		{
			std::cerr << "ERROR: cannot open " << fname << " (run " << (TString(tags[v]).BeginsWith("iter") ? "rununfolddata.sh" : Form("runsysunfold.sh %d", iter)) << ")" << std::endl;
			return;
		}
	}

	std::vector<TH2F *> hout;

	for (int ic = 0; ic < ncent; ic++)
	{
		TH2F *hnom2 = (TH2F *)fnom->Get(Form("h_xj_%d", ic));
		TH2F *hvar2[nvar];
		for (int v = 0; v < nvar; v++)
			hvar2[v] = (TH2F *)fvar[v]->Get(Form("h_xj_%d", ic));

		TH2F *hJES = (TH2F *)hnom2->Clone(Form("h_sys_JES_cent%d", ic));
		TH2F *hJER = (TH2F *)hnom2->Clone(Form("h_sys_JER_cent%d", ic));
		TH2F *hPrior = (TH2F *)hnom2->Clone(Form("h_sys_prior_cent%d", ic));
		TH2F *hIter = (TH2F *)hnom2->Clone(Form("h_sys_iter_cent%d", ic));
		TH2F *hTot = (TH2F *)hnom2->Clone(Form("h_sys_total_cent%d", ic));
		for (TH2F *h : {hJES, hJER, hPrior, hIter, hTot})
		{
			h->Reset();
			h->SetDirectory(nullptr);
			hout.push_back(h);
		}

		const int nfinal = hnom2->GetNbinsY();
		for (int ipt = 0; ipt < nfinal; ipt++)
		{
			double pt1low = hnom2->GetYaxis()->GetBinLowEdge(ipt + 1);
			double pt1high = hnom2->GetYaxis()->GetBinUpEdge(ipt + 1);

			auto project = [&](TH2F *h2, const char *name) -> TH1D *
			{
				TH1D *h = h2->ProjectionX(name, ipt + 1, ipt + 1);
				h->SetDirectory(nullptr);
				if (h->Integral() > 0)
					h->Scale(1. / h->Integral(), "width");
				return h;
			};
			TH1D *hnom = project(hnom2, Form("h_nom_cent%d_pt%d", ic, ipt));
			TH1D *hvar[nvar], *hratio[nvar];
			for (int v = 0; v < nvar; v++)
			{
				hvar[v] = project(hvar2[v], Form("h_%s_cent%d_pt%d", tags[v], ic, ipt));
				hratio[v] = (TH1D *)hvar[v]->Clone(Form("h_ratio_%s_cent%d_pt%d", tags[v], ic, ipt));
				hratio[v]->SetDirectory(nullptr);
				// variation / nominal, drawn without error bars (the samples are fully correlated)
				for (int ix = 1; ix <= hratio[v]->GetNbinsX(); ix++)
				{
					double n = hnom->GetBinContent(ix);
					hratio[v]->SetBinContent(ix, n > 0 ? hvar[v]->GetBinContent(ix) / n : 1.);
					hratio[v]->SetBinError(ix, 0);
				}
			}

			for (int ix = 1; ix <= hnom->GetNbinsX(); ix++)
			{
				double dev[nvar];
				for (int v = 0; v < nvar; v++)
					dev[v] = fabs(hratio[v]->GetBinContent(ix) - 1.);
				double jes = std::max(dev[0], dev[1]);
				double jer = std::max(dev[2], dev[3]);
				double prior = dev[4];
				double iters = std::max(dev[5], dev[6]);
				hJES->SetBinContent(ix, ipt + 1, jes);
				hJER->SetBinContent(ix, ipt + 1, jer);
				hPrior->SetBinContent(ix, ipt + 1, prior);
				hIter->SetBinContent(ix, ipt + 1, iters);
				hTot->SetBinContent(ix, ipt + 1, std::sqrt(jes * jes + jer * jer + prior * prior + iters * iters));
			}

			// draw: xJ with nominal + variations (top), variation / nominal with the total band (bottom)
			TCanvas *c = new TCanvas(Form("c_sys_cent%d_pt%d", ic, ipt), "", 700, 800);
			TPad *ptop = new TPad("ptop", "", 0, 0.35, 1, 1);
			TPad *pbot = new TPad("pbot", "", 0, 0, 1, 0.35);
			ptop->SetBottomMargin(0.02);
			pbot->SetTopMargin(0.02);
			pbot->SetBottomMargin(0.36);
			ptop->SetLeftMargin(0.16);
			pbot->SetLeftMargin(0.16);
			ptop->Draw();
			pbot->Draw();

			ptop->cd();
			hnom->SetMarkerStyle(20);
			hnom->SetMarkerColor(kBlack);
			hnom->SetLineColor(kBlack);
			double ymax = hnom->GetMaximum();
			for (int v = 0; v < nvar; v++)
				ymax = std::max(ymax, hvar[v]->GetMaximum());
			hnom->GetYaxis()->SetRangeUser(0, 2.4 * ymax);
			hnom->GetYaxis()->SetTitle("1/N dN/dx_{J}");
			hnom->GetYaxis()->SetTitleOffset(1.1);
			hnom->GetXaxis()->SetLabelSize(0);
			hnom->Draw("E1");
			for (int v = 0; v < nvar; v++)
			{
				hvar[v]->SetLineColor(colors[v]);
				hvar[v]->SetLineStyle(lstyles[v]);
				hvar[v]->SetLineWidth(2);
				hvar[v]->Draw("HIST SAME");
			}

			TLegend *leg = new TLegend(.17, .62, .5, .9);
			leg->SetFillStyle(0);
			leg->AddEntry("", "#it{#bf{sPHENIX}} Internal", "");
			leg->AddEntry("", Form("O+O #sqrt{s_{NN}} = 200 GeV, %s", cent_str[ic].c_str()), "");
			leg->AddEntry("", "anti-#it{k}_{#it{t}} #it{R} = 0.4, |#eta| < 0.7", "");
			leg->AddEntry("", Form("%.1f < p_{T1} < %.1f GeV, iter %d", pt1low, pt1high, iter), "");
			leg->Draw();
			TLegend *leg2 = new TLegend(.68, .44, .94, .9);
			leg2->SetTextSize(0.035);
			leg2->SetFillStyle(0);
			hnom->Draw("E1 SAME");
			leg2->AddEntry(hnom, "Nominal", "lep");
			for (int v = 0; v < nvar; v++)
				leg2->AddEntry(hvar[v], labels[v].c_str(), "l");
			leg2->Draw();

			pbot->cd();
			TH1D *hband = (TH1D *)hnom->Clone(Form("h_band_cent%d_pt%d", ic, ipt));
			hband->SetDirectory(nullptr);
			for (int ix = 1; ix <= hband->GetNbinsX(); ix++)
			{
				hband->SetBinContent(ix, 1.);
				hband->SetBinError(ix, hTot->GetBinContent(ix, ipt + 1));
			}
			hband->SetFillColorAlpha(kGray + 1, 0.5);
			hband->SetLineColor(kGray + 1);
			hband->SetMarkerSize(0);
			hband->GetYaxis()->SetRangeUser(0.7, 1.3);
			hband->GetYaxis()->SetTitle("Var. / Nom.");
			hband->GetYaxis()->SetNdivisions(505);
			hband->GetYaxis()->SetTitleSize(0.1);
			hband->GetYaxis()->SetTitleOffset(0.6);
			hband->GetYaxis()->SetLabelSize(0.09);
			hband->GetXaxis()->SetTitle("x_{J}");
			hband->GetXaxis()->SetTitleSize(0.11);
			hband->GetXaxis()->SetTitleOffset(0.95);
			hband->GetXaxis()->SetLabelSize(0.09);
			hband->Draw("E2");
			TLine *l1 = new TLine(hband->GetXaxis()->GetXmin(), 1, hband->GetXaxis()->GetXmax(), 1);
			l1->SetLineStyle(2);
			l1->Draw();
			for (int v = 0; v < nvar; v++)
			{
				hratio[v]->SetLineColor(colors[v]);
				hratio[v]->SetLineStyle(lstyles[v]);
				hratio[v]->SetLineWidth(2);
				hratio[v]->Draw("HIST SAME");
			}

			c->Print(Form("plots/sys_pt%d_cent%d.pdf", ipt, ic));
		}
	}

	// ---- systematics on the ratio to the reference (peripheral) class, with the breakdown by source ----
	auto sliceOf = [&](TFile *fin, int ic, int ipt, const char *name) -> TH1D *
	{
		TH1D *h = ((TH2F *)fin->Get(Form("h_xj_%d", ic)))->ProjectionX(name, ipt + 1, ipt + 1);
		h->SetDirectory(nullptr);
		if (h->Integral() > 0)
			h->Scale(1. / h->Integral(), "width");
		return h;
	};
	const int nsrc = 4;
	const char *srcNames[nsrc] = {"JES", "JER", "prior", "iter"};
	const char *srcLabels[nsrc] = {"JES", "JER", "Prior", "Iterations (#pm1)"};
	int srcColors[nsrc] = {kRed + 1, kGreen + 2, kOrange + 7, kAzure + 1};
	TH2F *hxjref = (TH2F *)fnom->Get("h_xj_0");
	const int nfinalR = hxjref->GetNbinsY();
	for (int ic = 0; ic < ncent; ic++)
	{
		if (ic == refCent)
			continue;
		TH2F *hR[nsrc + 2]; // sources, total, stat
		for (int k = 0; k < nsrc + 2; k++)
		{
			const char *nm = k < nsrc ? srcNames[k] : (k == nsrc ? "total" : "stat");
			hR[k] = (TH2F *)hxjref->Clone(Form("h_sysratio_%s_cent%d", nm, ic));
			hR[k]->Reset();
			hR[k]->SetDirectory(nullptr);
			hout.push_back(hR[k]);
		}

		for (int ipt = 0; ipt < nfinalR; ipt++)
		{
			double pt1low = hxjref->GetYaxis()->GetBinLowEdge(ipt + 1);
			double pt1high = hxjref->GetYaxis()->GetBinUpEdge(ipt + 1);

			TH1D *rnom = sliceOf(fnom, ic, ipt, Form("r_nom_cent%d_pt%d", ic, ipt));
			rnom->Divide(sliceOf(fnom, refCent, ipt, Form("r_nomref_cent%d_pt%d", ic, ipt)));
			TH1D *rvar[nvar];
			for (int v = 0; v < nvar; v++)
			{
				rvar[v] = sliceOf(fvar[v], ic, ipt, Form("r_%s_cent%d_pt%d", tags[v], ic, ipt));
				rvar[v]->Divide(sliceOf(fvar[v], refCent, ipt, Form("r_%sref_cent%d_pt%d", tags[v], ic, ipt)));
			}

			// relative uncertainties in percent, one TH1D per source for drawing
			TH1D *hb[nsrc + 2];
			for (int k = 0; k < nsrc + 2; k++)
			{
				hb[k] = (TH1D *)rnom->Clone(Form("hb_%d_cent%d_pt%d", k, ic, ipt));
				hb[k]->SetDirectory(nullptr);
				hb[k]->Reset();
			}
			for (int ix = 1; ix <= rnom->GetNbinsX(); ix++)
			{
				double n = rnom->GetBinContent(ix);
				if (n <= 0)
					continue;
				double dev[nvar];
				for (int v = 0; v < nvar; v++)
					dev[v] = fabs(rvar[v]->GetBinContent(ix) / n - 1.);
				double src[nsrc] = {std::max(dev[0], dev[1]), std::max(dev[2], dev[3]), dev[4], std::max(dev[5], dev[6])};
				double tot2 = 0;
				for (int k = 0; k < nsrc; k++)
				{
					tot2 += src[k] * src[k];
					hb[k]->SetBinContent(ix, 100. * src[k]);
					hR[k]->SetBinContent(ix, ipt + 1, src[k]);
				}
				double stat = rnom->GetBinError(ix) / n;
				hb[nsrc]->SetBinContent(ix, 100. * std::sqrt(tot2));
				hb[nsrc + 1]->SetBinContent(ix, 100. * stat);
				hR[nsrc]->SetBinContent(ix, ipt + 1, std::sqrt(tot2));
				hR[nsrc + 1]->SetBinContent(ix, ipt + 1, stat);
			}

			TCanvas *cb = new TCanvas(Form("c_sysratio_cent%d_pt%d", ic, ipt), "", 700, 600);
			cb->SetLeftMargin(0.15);
			double bmax = 0;
			for (int k = 0; k < nsrc + 2; k++)
				bmax = std::max(bmax, hb[k]->GetMaximum());
			TH1D *fr = (TH1D *)hb[nsrc]->Clone(Form("fr_cent%d_pt%d", ic, ipt));
			fr->SetDirectory(nullptr);
			fr->Reset();
			fr->GetYaxis()->SetRangeUser(0, 2.4 * bmax);
			fr->GetYaxis()->SetTitle(Form("Rel. uncertainty on ratio to %s [%%]", cent_str[refCent].c_str()));
			fr->GetXaxis()->SetTitle("x_{J}");
			fr->Draw("AXIS");
			for (int k = 0; k < nsrc; k++)
			{
				hb[k]->SetLineColor(srcColors[k]);
				hb[k]->SetLineWidth(2);
				hb[k]->Draw("HIST SAME");
			}
			hb[nsrc]->SetLineColor(kBlack);
			hb[nsrc]->SetLineWidth(3);
			hb[nsrc]->Draw("HIST SAME");
			hb[nsrc + 1]->SetLineColor(kGray + 2);
			hb[nsrc + 1]->SetLineStyle(2);
			hb[nsrc + 1]->SetLineWidth(2);
			hb[nsrc + 1]->Draw("HIST SAME");

			TLegend *lb = new TLegend(.19, .66, .55, .92);
			lb->SetFillStyle(0);
			lb->AddEntry("", "#it{#bf{sPHENIX}} Internal", "");
			lb->AddEntry("", Form("O+O #sqrt{s_{NN}} = 200 GeV, %s / %s", cent_str[ic].c_str(), cent_str[refCent].c_str()), "");
			lb->AddEntry("", "anti-#it{k}_{#it{t}} #it{R} = 0.4, |#eta| < 0.7", "");
			lb->AddEntry("", Form("%.1f < p_{T1} < %.1f GeV, iter %d", pt1low, pt1high, iter), "");
			lb->Draw();
			TLegend *lb2 = new TLegend(.68, .36, .93, .64);
			lb2->SetFillStyle(0);
			lb2->SetTextSize(0.04);
			lb2->AddEntry(hb[nsrc], "Total syst.", "l");
			for (int k = 0; k < nsrc; k++)
				lb2->AddEntry(hb[k], srcLabels[k], "l");
			lb2->AddEntry(hb[nsrc + 1], "Stat.", "l");
			lb2->Draw();

			cb->Print(Form("plots/sys_ratio_breakdown_pt%d_cent%d.pdf", ipt, ic));
		}
	}

	TFile *fout = new TFile(Form("hists/sys_iter%d.root", iter), "RECREATE");
	for (TH2F *h : hout)
		h->Write();
	fout->Close();
	std::cout << "wrote hists/sys_iter" << iter << ".root" << std::endl;
}
