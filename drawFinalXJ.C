#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

// Final unfolded xJ distributions per centrality, and their ratios to the most peripheral class, with
// statistical (bars: data + response-matrix toys, from unfoldData.C) and JES/JER/prior/iteration systematic (boxes)
// uncertainties.
// Inputs (same iteration everywhere):
//   hists/projections_unfold_iter<iter>.root          nominal (rununfolddata.sh)
//   hists/projections_unfold_<tag>_iter<iter>.root    tag = posJES, negJES, posJER, negJER, noPrior (runsysunfold.sh)
//   (noPrior = unfolded with the response without the pT1-pT2 prior reweighting, i.e. the primer pass)
//   hists/projections_unfold_iter<iter+-1>.root       iteration variation (rununfolddata.sh)
// Systematics are evaluated directly on each plotted quantity: for every variation the distribution (or the
// ratio to peripheral) is rebuilt from that variation's own unfold, and per bin
//   JES = max(|up/nom - 1|, |down/nom - 1|), JER and iterations (iter +- 1) likewise,
//   prior = |noPrior/nom - 1| (one-sided), total = JES (+) JER (+) prior (+) iter in quadrature.
// For the ratios this lets the JES/JER shifts that are common to central and peripheral cancel, instead of
// adding the two classes' systematics in quadrature.
// Output: plots/xj_final_pt<ipt>.pdf, and hists/final_xj_iter<iter>.root with the per-slice histograms
// (stat errors) and relative systematics.
void drawFinalXJ(int iter = 3, int refCent = 3)
{
	SetsPhenixStyle();
	TH1::SetDefaultSumw2();

	const int ncent = 4;
	std::string cent_str[ncent] = {"0-20%", "20-40%", "40-60%", "60-80%"};
	int colors[ncent] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2};
	int markers[ncent] = {20, 21, 33, 34};
	const int nvar = 7;
	const char *tags[nvar] = {"posJES", "negJES", "posJER", "negJER", "noPrior", "iterUp", "iterDown"};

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

	TH2F *hnom2[ncent], *hvar2[nvar][ncent];
	for (int ic = 0; ic < ncent; ic++)
	{
		hnom2[ic] = (TH2F *)fnom->Get(Form("h_xj_%d", ic));
		for (int v = 0; v < nvar; v++)
			hvar2[v][ic] = (TH2F *)fvar[v]->Get(Form("h_xj_%d", ic));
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
	// per-bin relative systematic from the variations of a quantity: JES (+) JER (+) prior (+) iterations
	auto relSys = [&](TH1D *nom, TH1D *var[nvar], const char *name) -> TH1D *
	{
		TH1D *hs = (TH1D *)nom->Clone(name);
		hs->SetDirectory(nullptr);
		hs->Reset();
		for (int ix = 1; ix <= nom->GetNbinsX(); ix++)
		{
			double n = nom->GetBinContent(ix);
			if (n <= 0)
				continue;
			double dev[nvar];
			for (int v = 0; v < nvar; v++)
				dev[v] = fabs(var[v]->GetBinContent(ix) / n - 1.);
			double jes = std::max(dev[0], dev[1]), jer = std::max(dev[2], dev[3]), prior = dev[4];
			double iters = std::max(dev[5], dev[6]);
			hs->SetBinContent(ix, std::sqrt(jes * jes + jer * jer + prior * prior + iters * iters));
		}
		return hs;
	};
	// systematic boxes: full bin width, height = value * relative systematic
	auto sysBoxes = [&](TH1D *h, TH1D *hrel, int color, const char *name) -> TGraphErrors *
	{
		TGraphErrors *g = new TGraphErrors();
		g->SetName(name);
		for (int ix = 1; ix <= h->GetNbinsX(); ix++)
		{
			double y = h->GetBinContent(ix);
			if (y <= 0)
				continue;
			int ip = g->GetN();
			g->SetPoint(ip, h->GetBinCenter(ix), y);
			g->SetPointError(ip, 0.5 * h->GetBinWidth(ix), y * hrel->GetBinContent(ix));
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

		TH1D *hnom[ncent], *hvar[nvar][ncent], *hsys[ncent];
		for (int ic = 0; ic < ncent; ic++)
		{
			hnom[ic] = slice(hnom2[ic], ipt, Form("h_xj_final_cent%d_pt%d", ic, ipt));
			TH1D *vv[nvar];
			for (int v = 0; v < nvar; v++)
				vv[v] = hvar[v][ic] = slice(hvar2[v][ic], ipt, Form("h_xj_%s_cent%d_pt%d", tags[v], ic, ipt));
			hsys[ic] = relSys(hnom[ic], vv, Form("h_xj_relsys_cent%d_pt%d", ic, ipt));
			style(hnom[ic], ic);
			toWrite.push_back(hnom[ic]);
			toWrite.push_back(hsys[ic]);
		}

		// ratios to the reference (peripheral) class: stat errors propagated as independent samples,
		// systematics from the ratio of each variation
		TH1D *hrat[ncent] = {}, *hratsys[ncent] = {};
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
			hratsys[ic] = relSys(hrat[ic], rv, Form("h_xj_ratio_relsys_cent%d_pt%d", ic, ipt));
			style(hrat[ic], ic);
			toWrite.push_back(hrat[ic]);
			toWrite.push_back(hratsys[ic]);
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
			ymax = std::max(ymax, hnom[ic]->GetMaximum() * (1 + hsys[ic]->GetMaximum()));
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
		leg3->AddEntry(gdummySys, "Syst. (JES, JER, prior, iter.)", "f");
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
