#ifndef RESPONSETOYS_H
#define RESPONSETOYS_H

// Response-matrix statistical uncertainty of a Bayesian unfold, shared by unfoldData.C and unfoldClosure.C.
// The same measured spectrum is unfolded nToys times, each with a response matrix whose bins are fluctuated
// within their MC statistical uncertainty, and the per-bin standard deviation of the unfolded results is taken.
// Each bin is fluctuated as a Poisson draw of its effective number of entries, n_eff = (w/sigma_w)^2, rescaled
// back to weighted units (no negative contents, sensible for sparse bins). The truth and measured spectra of the
// toy response are shifted by the change in the response projections, so the misses (truth - projection) are
// held fixed while efficiency and purity fluctuate with the matrix.
// hRespStat (content) receives the toy standard deviation per bin, and the bin errors of hUnfolded (on input: the
// RooUnfold measured-data errors) become data (+) response stat, in quadrature. nToys <= 1 does nothing.
// seed: fixed per centrality by the callers, so the same toy matrices are used for every iteration count.
void addResponseToyErrors(RooUnfoldResponse *resp, TH1D *hMeas, int nIterations, int nToys, unsigned seed,
						  TH1D *hUnfolded, TH1D *hRespStat, const char *tag)
{
	if (nToys <= 1)
		return;
	TH2D *hRespNom = (TH2D *)resp->Hresponse()->Clone(Form("hRespNom_%s", tag));
	TH1D *hMeasNom = (TH1D *)resp->Hmeasured()->Clone(Form("hRespMeasNom_%s", tag));
	TH1D *hTrueNom = (TH1D *)resp->Htruth()->Clone(Form("hRespTrueNom_%s", tag));
	hRespNom->SetDirectory(nullptr);
	hMeasNom->SetDirectory(nullptr);
	hTrueNom->SetDirectory(nullptr);
	TH1D *hProjXNom = hRespNom->ProjectionX(Form("hProjXNom_%s", tag), 0, -1);
	TH1D *hProjYNom = hRespNom->ProjectionY(Form("hProjYNom_%s", tag), 0, -1);
	hProjXNom->SetDirectory(nullptr);
	hProjYNom->SetDirectory(nullptr);

	const int nRespX = hRespNom->GetNbinsX();
	const int nRespY = hRespNom->GetNbinsY();
	const int nUnf = hUnfolded->GetNbinsX();
	std::vector<double> sum(nUnf + 2, 0.), sum2(nUnf + 2, 0.);
	TRandom3 rng(seed);

	for (int itoy = 0; itoy < nToys; itoy++)
	{
		TH2D *hRespToy = (TH2D *)hRespNom->Clone(Form("hRespToy_%s", tag));
		hRespToy->SetDirectory(nullptr);
		for (int ix = 1; ix <= nRespX; ix++)
			for (int iy = 1; iy <= nRespY; iy++)
			{
				double w = hRespNom->GetBinContent(ix, iy);
				double e = hRespNom->GetBinError(ix, iy);
				if (w <= 0 || e <= 0)
					continue;
				double neff = (w / e) * (w / e);
				double toy = rng.Poisson(neff) * (w / neff);
				hRespToy->SetBinContent(ix, iy, toy);
				hRespToy->SetBinError(ix, iy, e);
			}

		TH1D *hProjXToy = hRespToy->ProjectionX(Form("hProjXToy_%s", tag), 0, -1);
		TH1D *hProjYToy = hRespToy->ProjectionY(Form("hProjYToy_%s", tag), 0, -1);
		hProjXToy->SetDirectory(nullptr);
		hProjYToy->SetDirectory(nullptr);
		TH1D *hMeasToy = (TH1D *)hMeasNom->Clone(Form("hRespMeasToy_%s", tag));
		TH1D *hTrueToy = (TH1D *)hTrueNom->Clone(Form("hRespTrueToy_%s", tag));
		hMeasToy->SetDirectory(nullptr);
		hTrueToy->SetDirectory(nullptr);
		hMeasToy->Add(hProjXNom, -1);
		hMeasToy->Add(hProjXToy);
		hTrueToy->Add(hProjYNom, -1);
		hTrueToy->Add(hProjYToy);

		RooUnfoldResponse respToy(hMeasToy, hTrueToy, hRespToy, Form("respToy_%s", tag), "");
		RooUnfoldBayes unfoldToy(&respToy, hMeas, nIterations);
		unfoldToy.SetVerbose(0);
		// RooUnfoldBayes prints "Using response matrix priors" on every unfold regardless of
		// verbosity; silence stdout for the toys so the log isn't flooded
		gSystem->RedirectOutput("/dev/null", "a");
		TH1D *hToy = (TH1D *)unfoldToy.Hunfold(RooUnfold::kNoError);
		gSystem->RedirectOutput(0);
		for (int g = 1; g <= nUnf; g++)
		{
			double v = hToy->GetBinContent(g);
			sum[g] += v;
			sum2[g] += v * v;
		}
		delete hToy;
		delete hRespToy;
		delete hProjXToy;
		delete hProjYToy;
		delete hMeasToy;
		delete hTrueToy;
	}

	std::cout << tag << ": " << nToys << " response-matrix toy unfolds done" << std::endl;
	for (int g = 1; g <= nUnf; g++)
	{
		double mean = sum[g] / nToys;
		double var = (sum2[g] - nToys * mean * mean) / (nToys - 1);
		double respErr = var > 0 ? std::sqrt(var) : 0;
		hRespStat->SetBinContent(g, respErr);
		double dataErr = hUnfolded->GetBinError(g);
		hUnfolded->SetBinError(g, std::sqrt(dataErr * dataErr + respErr * respErr));
	}

	delete hRespNom;
	delete hMeasNom;
	delete hTrueNom;
	delete hProjXNom;
	delete hProjYNom;
}

#endif
