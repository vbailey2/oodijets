#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

// Final unfolded xJ distributions per centrality, and their ratios to the most peripheral class, with
// statistical (bars: data + response-matrix toys, from unfoldData.C) and JES/JER/prior/iteration/half-closure systematic (boxes)
// uncertainties.
// Inputs (same iteration everywhere):
//   hists/projections_unfold_iter<iter>.root          nominal (rununfolddata.sh)
//   hists/projections_unfold_<tag>_iter<iter>.root    tag = posJES, negJES, posJER, negJER, noPrior (runsysunfold.sh)
//   (noPrior = unfolded with the response without the pT1-pT2 prior reweighting, i.e. the primer pass)
//   hists/projections_unfold_iter<iter+-1>.root       iteration variation (rununfolddata.sh)
//   hists/projections_unfoldMC_Half_iter<iter>.root   half closure (runsysunfold.sh)
// Systematics are evaluated directly on each plotted quantity: for every variation the distribution (or the
// ratio to peripheral) is rebuilt from that variation's own unfold, and per bin
//   JES, JER and iterations (iter +- 1) are asymmetric: with signed shifts d = var/nom - 1 of the pair,
//     upper = max(0, d_a, d_b), lower = max(0, -d_a, -d_b)
//   (the largest shift in each direction; both members of a pair can push the same way, leaving one side 0),
//   prior = |noPrior/nom - 1| is symmetrized (one variation only),
//   half closure = |unfold_B / truth_B - 1| of the half closure, symmetrized (for the ratios:
//     |(unfold_c / unfold_ref) / (truth_c / truth_ref) - 1|),
//   total upper (lower) = quadrature sum of the upper (lower) components, the prior and the half closure.
// For the ratios this lets the JES/JER shifts that are common to central and peripheral cancel, instead of
// adding the two classes' systematics in quadrature.
// Output: plots/xj_final_pt<ipt>.pdf, and hists/final_xj_iter<iter>.root with the per-slice histograms
// (stat errors) and relative systematics (*_relsys_up / *_relsys_down, both positive).
// Switches doJES, doJER, doPrior, doIter, doHalf turn individual sources on/off. A switched-off source is
// replaced by the nominal (zero deviation; its input files are not needed) and is not drawn. Output names are
// the same whatever the switches, so a run with sources off overwrites the full result.
void drawFinalXJ(int iter = 3, int refCent = 3, bool doJES = true, bool doJER = true, bool doPrior = true,
				 bool doIter = false, bool doHalf = false)
{
	SetsPhenixStyle();
	TH1::SetDefaultSumw2();

	const int ncent = 4;
	std::string cent_str[ncent] = {"0-20%", "20-40%", "40-60%", "60-80%"};
	int colors[ncent] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2};
	int markers[ncent] = {20, 21, 33, 34};
	const int nvar = 7;
	const char *tags[nvar] = {"posJES", "negJES", "posJER", "negJER", "noPrior", "iterUp", "iterDown"};
	// source switches: a disabled variation reads the nominal (zero deviation)
	bool on[nvar] = {doJES, doJES, doJER, doJER, doPrior, doIter, doIter};

	TFile *fnom = TFile::Open(Form("hists/projections_unfold_iter%d.root", iter), "READ");
	if (!fnom || fnom->IsZombie())
	{
		std::cerr << "ERROR: cannot open hists/projections_unfold_iter" << iter << ".root" << std::endl;
		return;
	}
	// iterUp / iterDown are the nominal unfold at iter +- 1 (from rununfolddata.sh); the others come from
	// runsysunfold.sh. If iter - 1 < 1 there is no iterDown: it is replaced by the nominal (zero deviation),
	// so the iteration systematic is the one-sided iter + 1 deviation.
	TFile *fvar[nvar];
	for (int v = 0; v < nvar; v++)
	{
		if (!on[v])
		{
			fvar[v] = fnom;
			continue;
		}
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

	TFile *fclos = doHalf ? TFile::Open(Form("hists/projections_unfoldMC_Half_iter%d.root", iter), "READ") : nullptr;
	if (doHalf && (!fclos || fclos->IsZombie()))
	{
		std::cerr << "ERROR: cannot open hists/projections_unfoldMC_Half_iter" << iter << ".root (run runsysunfold.sh " << iter << ")" << std::endl;
		return;
	}

	TH2F *hnom2[ncent], *hvar2[nvar][ncent], *hclosU2[ncent], *hclosT2[ncent];
	for (int ic = 0; ic < ncent; ic++)
	{
		hnom2[ic] = (TH2F *)fnom->Get(Form("h_xj_%d", ic));
		for (int v = 0; v < nvar; v++)
			hvar2[v][ic] = (TH2F *)fvar[v]->Get(Form("h_xj_%d", ic));
		// half closure off: unfold = truth = nominal -> zero non-closure
		hclosU2[ic] = fclos ? (TH2F *)fclos->Get(Form("h_xjunfold_%d", ic)) : hnom2[ic];
		hclosT2[ic] = fclos ? (TH2F *)fclos->Get(Form("h_xjtrue_%d", ic)) : hnom2[ic];
	}
	const int nfinal = hnom2[0]->GetNbinsY();
	const double xmin = hnom2[0]->GetXaxis()->GetXmin(), xmax = hnom2[0]->GetXaxis()->GetXmax();

	// pT1 slice ipt of a projection, normalized to a unit-integral xJ density
	auto slice = [&](TH2F *h2, int ipt, const char *name) -> TH1D *
	{
		TH1D *h = h2->ProjectionX(name, ipt + 1, ipt + 1);
		h->SetDirectory(nullptr);
		if (h->Integral() > 0)
			h->Scale(1. / h->Integral(), "width");
		return h;
	};
	// per-bin relative systematic (upper, lower; both >= 0) from the variations of a quantity:
	// asymmetric JES, JER, iterations (+) symmetrized prior (+) symmetrized half closure (clU / clT - 1), in quadrature
	auto relSys = [&](TH1D *nom, TH1D *var[nvar], TH1D *clU, TH1D *clT, const char *name) -> std::pair<TH1D *, TH1D *>
	{
		TH1D *hu = (TH1D *)nom->Clone(Form("%s_up", name));
		TH1D *hd = (TH1D *)nom->Clone(Form("%s_down", name));
		for (TH1D *h : {hu, hd})
		{
			h->SetDirectory(nullptr);
			h->Reset();
		}
		for (int ix = 1; ix <= nom->GetNbinsX(); ix++)
		{
			double n = nom->GetBinContent(ix);
			if (n <= 0)
				continue;
			double d[nvar];
			for (int v = 0; v < nvar; v++)
				d[v] = var[v]->GetBinContent(ix) / n - 1.;
			double ct = clT->GetBinContent(ix);
			double half = ct > 0 ? clU->GetBinContent(ix) / ct - 1. : 0.;
			double up2 = d[4] * d[4] + half * half, dn2 = up2; // prior and half closure, symmetrized
			for (int a : {0, 2, 5})						 // JES, JER, iteration pairs (a, a + 1)
			{
				double up = std::max({0., d[a], d[a + 1]});
				double dn = std::max({0., -d[a], -d[a + 1]});
				up2 += up * up;
				dn2 += dn * dn;
			}
			hu->SetBinContent(ix, std::sqrt(up2));
			hd->SetBinContent(ix, std::sqrt(dn2));
		}
		return {hu, hd};
	};
	// systematic boxes: full bin width, from value * (1 - lower) to value * (1 + upper)
	auto sysBoxes = [&](TH1D *h, std::pair<TH1D *, TH1D *> rel, int color, const char *name) -> TGraphAsymmErrors *
	{
		TGraphAsymmErrors *g = new TGraphAsymmErrors();
		g->SetName(name);
		for (int ix = 1; ix <= h->GetNbinsX(); ix++)
		{
			double y = h->GetBinContent(ix);
			if (y <= 0)
				continue;
			int ip = g->GetN();
			double hw = 0.5 * h->GetBinWidth(ix);
			g->SetPoint(ip, h->GetBinCenter(ix), y);
			g->SetPointError(ip, hw, hw, y * rel.second->GetBinContent(ix), y * rel.first->GetBinContent(ix));
		}
		g->SetFillColorAlpha(color, 0.25);
		g->SetLineColor(color);
		return g;
	};
	auto style = [&](TH1D *h, int ic)
	{
		h->SetMarkerStyle(markers[ic]);
		h->SetMarkerColor(colors[ic]);
		h->SetLineColor(colors[ic]);
		h->SetMarkerSize(ic == 2 ? 1.5 : 1.1);
	};

	TFile *fout = new TFile(Form("hists/final_xj_iter%d.root", iter), "RECREATE");
	std::vector<TObject *> toWrite;

	for (int ipt = 0; ipt < nfinal; ipt++)
	{
		double pt1low = hnom2[0]->GetYaxis()->GetBinLowEdge(ipt + 1);
		double pt1high = hnom2[0]->GetYaxis()->GetBinUpEdge(ipt + 1);

		TH1D *hnom[ncent], *hvar[nvar][ncent];
		std::pair<TH1D *, TH1D *> hsys[ncent];
		TH1D *hclosU[ncent], *hclosT[ncent];
		for (int ic = 0; ic < ncent; ic++)
		{
			hnom[ic] = slice(hnom2[ic], ipt, Form("h_xj_final_cent%d_pt%d", ic, ipt));
			TH1D *vv[nvar];
			for (int v = 0; v < nvar; v++)
				vv[v] = hvar[v][ic] = slice(hvar2[v][ic], ipt, Form("h_xj_%s_cent%d_pt%d", tags[v], ic, ipt));
			hclosU[ic] = slice(hclosU2[ic], ipt, Form("h_closU_cent%d_pt%d", ic, ipt));
			hclosT[ic] = slice(hclosT2[ic], ipt, Form("h_closT_cent%d_pt%d", ic, ipt));
			hsys[ic] = relSys(hnom[ic], vv, hclosU[ic], hclosT[ic], Form("h_xj_relsys_cent%d_pt%d", ic, ipt));
			style(hnom[ic], ic);
			toWrite.push_back(hnom[ic]);
			toWrite.push_back(hsys[ic].first);
			toWrite.push_back(hsys[ic].second);
		}

		// ratios to the reference (peripheral) class: stat errors propagated as independent samples,
		// systematics from the ratio of each variation
		TH1D *hrat[ncent] = {};
		std::pair<TH1D *, TH1D *> hratsys[ncent];
		for (int ic = 0; ic < ncent; ic++)
		{
			if (ic == refCent)
				continue;
			hrat[ic] = (TH1D *)hnom[ic]->Clone(Form("h_xj_ratio_cent%d_pt%d", ic, ipt));
			hrat[ic]->SetDirectory(nullptr);
			hrat[ic]->Divide(hnom[refCent]);
			TH1D *rv[nvar];
			for (int v = 0; v < nvar; v++)
			{
				rv[v] = (TH1D *)hvar[v][ic]->Clone(Form("h_ratio_%s_cent%d_pt%d", tags[v], ic, ipt));
				rv[v]->SetDirectory(nullptr);
				rv[v]->Divide(hvar[v][refCent]);
			}
			TH1D *rcU = (TH1D *)hclosU[ic]->Clone(Form("h_closratioU_cent%d_pt%d", ic, ipt));
			TH1D *rcT = (TH1D *)hclosT[ic]->Clone(Form("h_closratioT_cent%d_pt%d", ic, ipt));
			rcU->SetDirectory(nullptr);
			rcT->SetDirectory(nullptr);
			rcU->Divide(hclosU[refCent]);
			rcT->Divide(hclosT[refCent]);
			hratsys[ic] = relSys(hrat[ic], rv, rcU, rcT, Form("h_xj_ratio_relsys_cent%d_pt%d", ic, ipt));
			style(hrat[ic], ic);
			toWrite.push_back(hrat[ic]);
			toWrite.push_back(hratsys[ic].first);
			toWrite.push_back(hratsys[ic].second);
		}

		TCanvas *c = new TCanvas(Form("c_final_pt%d", ipt), "", 700, 800);
		TPad *ptop = new TPad(Form("ptop%d", ipt), "", 0, 0.35, 1, 1);
		TPad *pbot = new TPad(Form("pbot%d", ipt), "", 0, 0, 1, 0.35);
		ptop->SetBottomMargin(0.02);
		ptop->SetLeftMargin(0.16);
		pbot->SetTopMargin(0.02);
		pbot->SetBottomMargin(0.36);
		pbot->SetLeftMargin(0.16);
		ptop->Draw();
		pbot->Draw();

		// top: distributions
		ptop->cd();
		double ymax = 0;
		for (int ic = 0; ic < ncent; ic++)
			ymax = std::max(ymax, hnom[ic]->GetMaximum() * (1 + hsys[ic].first->GetMaximum()));
		TH1D *frame = new TH1D(Form("frame_top_pt%d", ipt), "", 1, xmin, xmax);
		frame->SetDirectory(nullptr);
		frame->GetYaxis()->SetRangeUser(0, 1.55 * ymax);
		frame->GetYaxis()->SetTitle("1/N dN/dx_{J}");
		frame->GetYaxis()->SetTitleOffset(1.1);
		frame->GetXaxis()->SetLabelSize(0);
		frame->Draw("AXIS");
		for (int ic = 0; ic < ncent; ic++)
			sysBoxes(hnom[ic], hsys[ic], colors[ic], Form("g_sys_cent%d_pt%d", ic, ipt))->Draw("2 SAME");
		for (int ic = 0; ic < ncent; ic++)
			hnom[ic]->Draw("E1 X0 SAME");

		TLegend *leg = new TLegend(.19, .62, .55, .9);
		leg->SetFillStyle(0);
		leg->AddEntry("", "#it{#bf{sPHENIX}} Internal", "");
		leg->AddEntry("", "O+O #sqrt{s_{NN}} = 200 GeV", "");
		leg->AddEntry("", "anti-#it{k}_{#it{t}} #it{R} = 0.4, |#eta| < 0.7", "");
		leg->AddEntry("", Form("%.1f < p_{T,1} < %.1f GeV", pt1low, pt1high), "");
		leg->AddEntry("", "p_{T,2} > 9.4 GeV, |#Delta#phi| > 3#pi/4", "");
		leg->Draw();
		TLegend *leg2 = new TLegend(.68, .64, .9, .9);
		leg2->SetFillStyle(0);
		for (int ic = 0; ic < ncent; ic++)
			leg2->AddEntry(hnom[ic], cent_str[ic].c_str(), "p");
		leg2->Draw();
		TLegend *leg3 = new TLegend(.19, .47, .55, .59);
		leg3->SetFillStyle(0);
		leg3->SetTextSize(0.035);
		TH1D *hdummyStat = new TH1D(Form("dstat%d", ipt), "", 1, 0, 1);
		hdummyStat->SetDirectory(nullptr);
		hdummyStat->SetMarkerStyle(20);
		hdummyStat->SetMarkerColor(kGray + 2);
		hdummyStat->SetLineColor(kGray + 2);
		TGraphErrors *gdummySys = new TGraphErrors();
		gdummySys->SetFillColorAlpha(kGray + 2, 0.25);
		gdummySys->SetLineColor(kGray + 2);
		leg3->AddEntry(hdummyStat, "Stat. (data + response)", "lep");
		std::vector<std::string> srcOn;
		if (doJES) srcOn.push_back("JES");
		if (doJER) srcOn.push_back("JER");
		if (doPrior) srcOn.push_back("prior");
		if (doIter) srcOn.push_back("iter.");
		if (doHalf) srcOn.push_back("closure");
		std::string srcStr;
		for (size_t k = 0; k < srcOn.size(); k++)
			srcStr += (k ? ", " : "") + srcOn[k];
		leg3->AddEntry(gdummySys, srcOn.empty() ? "Syst. (none)" : Form("Syst. (%s)", srcStr.c_str()), "f");
		leg3->Draw();

		// bottom: ratios to peripheral
		pbot->cd();
		TH1D *frameb = new TH1D(Form("frame_bot_pt%d", ipt), "", 1, xmin, xmax);
		frameb->SetDirectory(nullptr);
		if (ipt == 0)
			frameb->GetYaxis()->SetRangeUser(0.75, 1.5); // lowest pT1 slice: small deviations, zoom in
		else
			frameb->GetYaxis()->SetRangeUser(0.3, 2.0);
		frameb->GetYaxis()->SetTitle(Form("Ratio to %s", cent_str[refCent].c_str()));
		frameb->GetYaxis()->SetNdivisions(505);
		frameb->GetYaxis()->SetTitleSize(0.09);
		frameb->GetYaxis()->SetTitleOffset(0.75);
		frameb->GetYaxis()->SetLabelSize(0.09);
		frameb->GetXaxis()->SetTitle("x_{J}");
		frameb->GetXaxis()->SetTitleSize(0.11);
		frameb->GetXaxis()->SetTitleOffset(0.95);
		frameb->GetXaxis()->SetLabelSize(0.09);
		frameb->Draw("AXIS");
		TLine *l1 = new TLine(xmin, 1, xmax, 1);
		l1->SetLineStyle(2);
		l1->Draw();
		for (int ic = 0; ic < ncent; ic++)
			if (hrat[ic])
				sysBoxes(hrat[ic], hratsys[ic], colors[ic], Form("g_ratiosys_cent%d_pt%d", ic, ipt))->Draw("2 SAME");
		for (int ic = 0; ic < ncent; ic++)
			if (hrat[ic])
				hrat[ic]->Draw("E1 X0 SAME");

		c->Print(Form("plots/xj_final_pt%d.pdf", ipt));
	}

	fout->cd();
	for (TObject *o : toWrite)
		o->Write();
	fout->Close();
	std::cout << "wrote plots/xj_final_pt*.pdf and hists/final_xj_iter" << iter << ".root" << std::endl;
}
