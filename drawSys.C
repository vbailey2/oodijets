#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

// Systematic uncertainties (JES, JER, prior, number of iterations, half closure) on the unfolded xJ distributions.
// Inputs (from rununfolddata.sh and runsysunfold.sh at the same iteration):
//   hists/projections_unfold_iter<iter>.root            nominal
//   hists/projections_unfold_<tag>_iter<iter>.root      tag = posJES, negJES, posJER, negJER, noPrior
//   (noPrior = unfolded with the response without the pT1-pT2 prior reweighting, i.e. the primer pass)
//   hists/projections_unfold_iter<iter+-1>.root          iteration variation (nominal response, iter +- 1)
//   hists/projections_unfoldMC_Half_iter<iter>.root      half closure (MC half B unfolded with the half-A response)
// Each pT1 slice is normalized to a unit-integral xJ density. Per bin, the relative deviation of each
// variation from nominal is d = var / nom - 1 (signed). JES, JER and iterations (iter +- 1) are asymmetric:
// for a pair (a, b), upper = max(0, d_a, d_b) and lower = max(0, -d_a, -d_b) (largest shift each way; both
// members can push the same way, leaving one side 0). The prior (one variation) is symmetrized: |d_noPrior|.
// Half closure (as in danjlis/dijet-unfolding): |unfold_B / truth_B - 1| of the half closure, symmetrized.
// Total upper (lower) = quadrature sum of the upper (lower) components, the prior and the half closure.
// Output: plots/sys_pt<ipt>_cent<ic>.pdf (xJ with variations on top, variation/nominal below) and
// hists/sys_iter<iter>.root with the relative uncertainties (xJ vs pT1, all >= 0) h_sys_{prior,half}_cent<ic> and
// h_sys_{JES,JER,iter,total}_{up,down}_cent<ic>.
// Ratio to the reference (peripheral) class refCent: the same systematics evaluated on the ratio itself (each
// variation's central / peripheral vs the nominal one, so shifts common to both classes cancel, as in
// drawFinalXJ.C; half closure: |(unfold_c / unfold_ref) / (truth_c / truth_ref) - 1|). Breakdown plots plots/sys_ratio_breakdown_pt<ipt>_cent<ic>.pdf show the relative
// uncertainty of each source (upper above 0, lower below), the total, and the statistical uncertainty of
// the ratio; the histograms are h_sysratio_{prior,half,stat}_cent<ic> and h_sysratio_{JES,JER,iter,total}_{up,down}_cent<ic>.
// Switches doJES, doJER, doPrior, doIter, doHalf turn individual sources on/off. A switched-off source is
// replaced by the nominal (zero deviation; its input files are not needed) and is not drawn. Output names are
// the same whatever the switches, so a run with sources off overwrites the full result.
void drawSys(int iter = 3, int refCent = 3, bool doJES = true, bool doJER = true, bool doPrior = true,
			 bool doIter = false, bool doHalf = false)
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
	// source switches: a disabled variation reads the nominal (zero deviation)
	bool on[nvar] = {doJES, doJES, doJER, doJER, doPrior, doIter, doIter};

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


	// half closure at the same iteration (runsysunfold.sh): MC half B unfolded with the half-A response
	TFile *fclos = doHalf ? TFile::Open(Form("hists/projections_unfoldMC_Half_iter%d.root", iter), "READ") : nullptr;
	if (doHalf && (!fclos || fclos->IsZombie()))
	{
		std::cerr << "ERROR: cannot open hists/projections_unfoldMC_Half_iter" << iter << ".root (run runsysunfold.sh " << iter << ")" << std::endl;
		return;
	}

	std::vector<TH2F *> hout;

	for (int ic = 0; ic < ncent; ic++)
	{
		TH2F *hnom2 = (TH2F *)fnom->Get(Form("h_xj_%d", ic));
		TH2F *hvar2[nvar];
		for (int v = 0; v < nvar; v++)
			hvar2[v] = (TH2F *)fvar[v]->Get(Form("h_xj_%d", ic));

		// [0] = upper, [1] = lower
		TH2F *hJES[2], *hJER[2], *hIter[2], *hTot[2];
		const char *side[2] = {"up", "down"};
		for (int k = 0; k < 2; k++)
		{
			hJES[k] = (TH2F *)hnom2->Clone(Form("h_sys_JES_%s_cent%d", side[k], ic));
			hJER[k] = (TH2F *)hnom2->Clone(Form("h_sys_JER_%s_cent%d", side[k], ic));
			hIter[k] = (TH2F *)hnom2->Clone(Form("h_sys_iter_%s_cent%d", side[k], ic));
			hTot[k] = (TH2F *)hnom2->Clone(Form("h_sys_total_%s_cent%d", side[k], ic));
		}
		TH2F *hPrior = (TH2F *)hnom2->Clone(Form("h_sys_prior_cent%d", ic));
		TH2F *hHalf = (TH2F *)hnom2->Clone(Form("h_sys_half_cent%d", ic));
		// half closure off: unfold = truth = nominal -> zero non-closure
		TH2F *hclosU2 = fclos ? (TH2F *)fclos->Get(Form("h_xjunfold_%d", ic)) : hnom2;
		TH2F *hclosT2 = fclos ? (TH2F *)fclos->Get(Form("h_xjtrue_%d", ic)) : hnom2;
		for (TH2F *h : {hJES[0], hJES[1], hJER[0], hJER[1], hIter[0], hIter[1], hTot[0], hTot[1], hPrior, hHalf})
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

			TH1D *hclosU = project(hclosU2, Form("h_closU_cent%d_pt%d", ic, ipt));
			TH1D *hclosT = project(hclosT2, Form("h_closT_cent%d_pt%d", ic, ipt));
			// half closure, drawn as 1 +- |non-closure| in the ratio panel
			TH1D *hhalfLine[2];
			for (int k = 0; k < 2; k++)
			{
				hhalfLine[k] = (TH1D *)hnom->Clone(Form("h_halfline%d_cent%d_pt%d", k, ic, ipt));
				hhalfLine[k]->SetDirectory(nullptr);
				hhalfLine[k]->Reset();
			}

			for (int ix = 1; ix <= hnom->GetNbinsX(); ix++)
			{
				double d[nvar];
				for (int v = 0; v < nvar; v++)
					d[v] = hratio[v]->GetBinContent(ix) - 1.;
				double prior = fabs(d[4]);
				hPrior->SetBinContent(ix, ipt + 1, prior);
				double ct = hclosT->GetBinContent(ix);
				double half = ct > 0 ? fabs(hclosU->GetBinContent(ix) / ct - 1.) : 0.;
				hHalf->SetBinContent(ix, ipt + 1, half);
				hhalfLine[0]->SetBinContent(ix, 1. + half);
				hhalfLine[1]->SetBinContent(ix, 1. - half);
				double tot2[2] = {prior * prior + half * half, prior * prior + half * half};
				TH2F **hpair[3] = {hJES, hJER, hIter};
				int first[3] = {0, 2, 5};
				for (int s = 0; s < 3; s++)
				{
					int a = first[s];
					double ud[2] = {std::max({0., d[a], d[a + 1]}), std::max({0., -d[a], -d[a + 1]})};
					for (int k = 0; k < 2; k++)
					{
						hpair[s][k]->SetBinContent(ix, ipt + 1, ud[k]);
						tot2[k] += ud[k] * ud[k];
					}
				}
				for (int k = 0; k < 2; k++)
					hTot[k]->SetBinContent(ix, ipt + 1, std::sqrt(tot2[k]));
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
			hnom->GetYaxis()->SetRangeUser(0, 2.7 * ymax);
			hnom->GetYaxis()->SetTitle("1/N dN/dx_{J}");
			hnom->GetYaxis()->SetTitleOffset(1.1);
			hnom->GetXaxis()->SetLabelSize(0);
			hnom->Draw("E1");
			for (int v = 0; v < nvar; v++)
			{
				if (!on[v])
					continue;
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
			TLegend *leg2 = new TLegend(.68, .4, .94, .9);
			leg2->SetTextSize(0.035);
			leg2->SetFillStyle(0);
			hnom->Draw("E1 SAME");
			leg2->AddEntry(hnom, "Nominal", "lep");
			for (int v = 0; v < nvar; v++)
				if (on[v])
					leg2->AddEntry(hvar[v], labels[v].c_str(), "l");
			if (doHalf)
				leg2->AddEntry(hhalfLine[0], "Half closure (#pm)", "l");
			leg2->Draw();

			pbot->cd();
			// frame for the ratio panel, and the asymmetric total band around 1
			TH1D *hband = (TH1D *)hnom->Clone(Form("h_band_cent%d_pt%d", ic, ipt));
			hband->SetDirectory(nullptr);
			hband->Reset();
			TGraphAsymmErrors *gband = new TGraphAsymmErrors();
			for (int ix = 1; ix <= hband->GetNbinsX(); ix++)
			{
				double hw = 0.5 * hband->GetBinWidth(ix);
				gband->SetPoint(ix - 1, hband->GetBinCenter(ix), 1.);
				gband->SetPointError(ix - 1, hw, hw, hTot[1]->GetBinContent(ix, ipt + 1), hTot[0]->GetBinContent(ix, ipt + 1));
			}
			gband->SetFillColorAlpha(kGray + 1, 0.5);
			gband->SetLineColor(kGray + 1);
			hband->GetYaxis()->SetRangeUser(0.8, 1.2);
			hband->GetYaxis()->SetTitle("Var. / Nom.");
			hband->GetYaxis()->SetNdivisions(505);
			hband->GetYaxis()->SetTitleSize(0.1);
			hband->GetYaxis()->SetTitleOffset(0.6);
			hband->GetYaxis()->SetLabelSize(0.09);
			hband->GetXaxis()->SetTitle("x_{J}");
			hband->GetXaxis()->SetTitleSize(0.11);
			hband->GetXaxis()->SetTitleOffset(0.95);
			hband->GetXaxis()->SetLabelSize(0.09);
			hband->Draw("AXIS");
			gband->Draw("2 SAME");
			TLine *l1 = new TLine(hband->GetXaxis()->GetXmin(), 1, hband->GetXaxis()->GetXmax(), 1);
			l1->SetLineStyle(2);
			l1->Draw();
			for (int v = 0; v < nvar; v++)
			{
				if (!on[v])
					continue;
				hratio[v]->SetLineColor(colors[v]);
				hratio[v]->SetLineStyle(lstyles[v]);
				hratio[v]->SetLineWidth(2);
				hratio[v]->Draw("HIST SAME");
			}
			for (int k = 0; k < 2 && doHalf; k++)
			{
				hhalfLine[k]->SetLineColor(kViolet + 1);
				hhalfLine[k]->SetLineStyle(3);
				hhalfLine[k]->SetLineWidth(3);
				hhalfLine[k]->Draw("HIST SAME");
			}
			// relative statistical uncertainty of the nominal as error bars around 1
			TH1D *hstatBar = (TH1D *)hnom->Clone(Form("h_statbar_cent%d_pt%d", ic, ipt));
			hstatBar->SetDirectory(nullptr);
			for (int ix = 1; ix <= hstatBar->GetNbinsX(); ix++)
			{
				double n = hnom->GetBinContent(ix);
				hstatBar->SetBinContent(ix, 1.);
				hstatBar->SetBinError(ix, n > 0 ? hnom->GetBinError(ix) / n : 0.);
			}
			hstatBar->SetLineColor(kGray + 2);
			hstatBar->SetLineWidth(2);
			hstatBar->SetMarkerColor(kGray + 2);
			hstatBar->SetMarkerStyle(20);
			hstatBar->SetMarkerSize(0.8);
			hstatBar->Draw("E1 X0 SAME");
			leg2->AddEntry(hstatBar, "Stat. (nominal)", "ep");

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
	const int nsrc = 5;
	const char *srcNames[nsrc] = {"JES", "JER", "prior", "iter", "half"};
	const char *srcLabels[nsrc] = {"JES", "JER", "Prior (sym.)", "Iterations (#pm1)", "Half closure (sym.)"};
	int srcColors[nsrc] = {kRed + 1, kGreen + 2, kOrange + 7, kAzure + 1, kViolet + 1};
	auto isSym = [](int k) { return k == 2 || k == 4; }; // prior, half closure: saved once
	bool srcOn[nsrc] = {doJES, doJER, doPrior, doIter, doHalf};
	TH2F *hxjref = (TH2F *)fnom->Get("h_xj_0");
	const int nfinalR = hxjref->GetNbinsY();
	for (int ic = 0; ic < ncent; ic++)
	{
		if (ic == refCent)
			continue;
		// [source or total][up, down]; prior and half closure are symmetric (saved once), stat is the ratio's stat. uncertainty
		TH2F *hR[nsrc + 1][2];
		for (int k = 0; k < nsrc + 1; k++)
			for (int j = 0; j < 2; j++)
			{
				const char *nm = k < nsrc ? srcNames[k] : "total";
				hR[k][j] = (TH2F *)hxjref->Clone(isSym(k) ? Form("h_sysratio_%s_cent%d_%d", nm, ic, j) : Form("h_sysratio_%s_%s_cent%d", nm, j == 0 ? "up" : "down", ic));
				if (isSym(k))
					hR[k][j]->SetName(Form("h_sysratio_%s_cent%d", nm, ic));
				hR[k][j]->Reset();
				hR[k][j]->SetDirectory(nullptr);
				if (!isSym(k) || j == 0)
					hout.push_back(hR[k][j]);
			}
		TH2F *hRstat = (TH2F *)hxjref->Clone(Form("h_sysratio_stat_cent%d", ic));
		hRstat->Reset();
		hRstat->SetDirectory(nullptr);
		hout.push_back(hRstat);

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
			// half-closure double ratio: (unfold_c / unfold_ref) / (truth_c / truth_ref)
			auto closSlice = [&](const char *hname, int jc, const char *name) -> TH1D *
			{
				// half closure off: unfold = truth = nominal -> zero non-closure
				TH2F *h2c = fclos ? (TH2F *)fclos->Get(Form("%s_%d", hname, jc)) : (TH2F *)fnom->Get(Form("h_xj_%d", jc));
				TH1D *h = h2c->ProjectionX(name, ipt + 1, ipt + 1);
				h->SetDirectory(nullptr);
				if (h->Integral() > 0)
					h->Scale(1. / h->Integral(), "width");
				return h;
			};
			TH1D *rclos = closSlice("h_xjunfold", ic, Form("rc_u_cent%d_pt%d", ic, ipt));
			rclos->Divide(closSlice("h_xjunfold", refCent, Form("rc_uref_cent%d_pt%d", ic, ipt)));
			TH1D *rclosT = closSlice("h_xjtrue", ic, Form("rc_t_cent%d_pt%d", ic, ipt));
			rclosT->Divide(closSlice("h_xjtrue", refCent, Form("rc_tref_cent%d_pt%d", ic, ipt)));

			// relative uncertainties in percent for drawing: [source or total][0 = upper (> 0), 1 = lower (< 0)],
			// plus +- stat
			TH1D *hb[nsrc + 1][2], *hbs[2];
			for (int k = 0; k <= nsrc + 1; k++)
				for (int j = 0; j < 2; j++)
				{
					TH1D *h = (TH1D *)rnom->Clone(Form("hb_%d_%d_cent%d_pt%d", k, j, ic, ipt));
					h->SetDirectory(nullptr);
					h->Reset();
					if (k <= nsrc)
						hb[k][j] = h;
					else
						hbs[j] = h;
				}
			for (int ix = 1; ix <= rnom->GetNbinsX(); ix++)
			{
				double n = rnom->GetBinContent(ix);
				if (n <= 0)
					continue;
				double d[nvar];
				for (int v = 0; v < nvar; v++)
					d[v] = rvar[v]->GetBinContent(ix) / n - 1.;
				double ctr = rclosT->GetBinContent(ix);
				double half = ctr > 0 ? fabs(rclos->GetBinContent(ix) / ctr - 1.) : 0.;
				// [source][up, down]: JES, JER, prior (symmetrized), iterations, half closure (symmetrized)
				double src[nsrc][2] = {{std::max({0., d[0], d[1]}), std::max({0., -d[0], -d[1]})},
									   {std::max({0., d[2], d[3]}), std::max({0., -d[2], -d[3]})},
									   {fabs(d[4]), fabs(d[4])},
									   {std::max({0., d[5], d[6]}), std::max({0., -d[5], -d[6]})},
									   {half, half}};
				for (int j = 0; j < 2; j++)
				{
					double tot2 = 0;
					for (int k = 0; k < nsrc; k++)
					{
						tot2 += src[k][j] * src[k][j];
						hb[k][j]->SetBinContent(ix, (j == 0 ? 100. : -100.) * src[k][j]);
						hR[k][j]->SetBinContent(ix, ipt + 1, src[k][j]);
					}
					hb[nsrc][j]->SetBinContent(ix, (j == 0 ? 100. : -100.) * std::sqrt(tot2));
					hR[nsrc][j]->SetBinContent(ix, ipt + 1, std::sqrt(tot2));
				}
				double stat = rnom->GetBinError(ix) / n;
				hbs[0]->SetBinContent(ix, 100. * stat);
				hbs[1]->SetBinContent(ix, -100. * stat);
				hRstat->SetBinContent(ix, ipt + 1, stat);
			}

			TCanvas *cb = new TCanvas(Form("c_sysratio_cent%d_pt%d", ic, ipt), "", 700, 600);
			cb->SetLeftMargin(0.15);
			double bmax = std::max(hbs[0]->GetMaximum(), std::max(hb[nsrc][0]->GetMaximum(), -hb[nsrc][1]->GetMinimum()));
			if (bmax <= 0)
				bmax = 1;
			TH1D *fr = (TH1D *)hb[nsrc][0]->Clone(Form("fr_cent%d_pt%d", ic, ipt));
			fr->SetDirectory(nullptr);
			fr->Reset();
			fr->GetYaxis()->SetRangeUser(-1.3 * bmax, 3.7 * bmax);
			fr->GetYaxis()->SetTitle(Form("Rel. uncertainty on ratio to %s [%%]", cent_str[refCent].c_str()));
			fr->GetXaxis()->SetTitle("x_{J}");
			fr->Draw("AXIS");
			TLine *l0 = new TLine(fr->GetXaxis()->GetXmin(), 0, fr->GetXaxis()->GetXmax(), 0);
			l0->SetLineStyle(3);
			l0->Draw();
			for (int j = 0; j < 2; j++)
			{
				for (int k = 0; k < nsrc; k++)
				{
					if (!srcOn[k])
						continue;
					hb[k][j]->SetLineColor(srcColors[k]);
					hb[k][j]->SetLineWidth(2);
					hb[k][j]->Draw("HIST SAME");
				}
				hb[nsrc][j]->SetLineColor(kBlack);
				hb[nsrc][j]->SetLineWidth(3);
				hb[nsrc][j]->Draw("HIST SAME");
			}
			// statistical uncertainty of the ratio as error bars around 0
			TH1D *hstatBar = (TH1D *)hbs[0]->Clone(Form("hstatbar_cent%d_pt%d", ic, ipt));
			hstatBar->SetDirectory(nullptr);
			for (int ix = 1; ix <= hstatBar->GetNbinsX(); ix++)
			{
				hstatBar->SetBinError(ix, hbs[0]->GetBinContent(ix));
				hstatBar->SetBinContent(ix, 0.);
			}
			hstatBar->SetLineColor(kGray + 2);
			hstatBar->SetLineWidth(2);
			hstatBar->SetMarkerColor(kGray + 2);
			hstatBar->SetMarkerStyle(20);
			hstatBar->SetMarkerSize(0.8);
			hstatBar->Draw("E1 X0 SAME");

			TLegend *lb = new TLegend(.19, .68, .55, .93);
			lb->SetFillStyle(0);
			lb->AddEntry("", "#it{#bf{sPHENIX}} Internal", "");
			lb->AddEntry("", Form("O+O #sqrt{s_{NN}} = 200 GeV, %s / %s", cent_str[ic].c_str(), cent_str[refCent].c_str()), "");
			lb->AddEntry("", "anti-#it{k}_{#it{t}} #it{R} = 0.4, |#eta| < 0.7", "");
			lb->AddEntry("", Form("%.1f < p_{T1} < %.1f GeV, iter %d", pt1low, pt1high, iter), "");
			lb->Draw();
			TLegend *lb2 = new TLegend(.19, .51, .93, .665);
			lb2->SetNColumns(3);
			lb2->SetFillStyle(0);
			lb2->SetTextSize(0.035);
			lb2->AddEntry(hb[nsrc][0], "Total syst.", "l");
			for (int k = 0; k < nsrc; k++)
				if (srcOn[k])
					lb2->AddEntry(hb[k][0], srcLabels[k], "l");
			lb2->AddEntry(hstatBar, "Stat.", "ep");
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
