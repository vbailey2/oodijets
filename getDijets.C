#include "truth_sumet_weight.h"
#include <cmath>

const int nCentBins = 4;
double centbins[nCentBins + 1] = {0, 20, 40, 60, 80};
std::string cent_str[nCentBins] = {"0-20%", "20-40%", "40-60%", "60-80%"};

auto FindCentBin = [](float centbin_pct) -> int
{
	for (int i = 0; i < nCentBins; i++)
	{
		if (centbin_pct >= centbins[i] && centbin_pct < centbins[i + 1])
			return i;
	}
	return -1;
};

// for putting 2D response into 1D & back
int GlobalBin(int ix, int iy, int nBinsY)
{
	return (ix - 1) * nBinsY + iy;
}

void InverseGlobalBin(int globalBin, int nBinsY, int &ix, int &iy)
{
	int g = globalBin - 1; // 0-based
	ix = g / nBinsY + 1;
	iy = g % nBinsY + 1;
}

void getDijets(string infile = "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/SkimmedTrees/outree_skimjet_MC_inclusive_merged.root", string outfile = "output.root", bool ismc = true, bool usetotalcaloreweight = false, int sample_count_threshold = 0, bool useprior = false, double min_column_entries = 50, double jes_shift = 0, double jer_smear = 0, int split_seed = -1)
{
	// Response-matrix systematics (MC only; the nominal JES/JER is already applied upstream in the calibrated
	// pT branch). Applied per reco jet before the dijet selection, so the reco cuts, measured histograms and
	// response all see the varied pT. A reco jet's matched truth jet is the closest one within dR < 0.3.
	//   jes_shift: reco pT += jes_shift * pT_truth (e.g. +0.03 / -0.03 for a +-3% JES variation)
	//   jer_smear > 0: reco pT += Gaus(0, jer_smear * pT_truth)  (resolution widened by jer_smear in quadrature)
	//   jer_smear < 0: the residual around the nominal mean response is shrunk so the relative resolution
	//                  becomes sqrt(sigma_nom^2 - jer_smear^2); sigma_nom(pT_truth, centrality) and the mean
	//                  are the std dev / mean of h_jet_response in the first-pass hists/histMC.root
	// Reco jets with no matched truth jet get the JES shift as a fraction of their own pT and no extra JER.
	// min_column_entries: on the gated passes, a truth (pT1, pT2) cell is only unfolded if its whole response
	// column has at least this many raw first-pass MC entries in migration cells that pass the per-cell gating.
	// Matched entries from a truth cell below that are treated as fakes (truth outside the unfolding phase
	// space) and its misses are dropped: a column built from a handful of MC events has a tiny, noisy
	// efficiency and the Bayesian iterations run away in it (e.g. pT1 18-21, pT2 6.3-7.2 GeV: 14 entries).
	// useprior: also reweight the MC by a per-centrality truth (pT1, pT2) weight from hists/prior_reweight.root
	// (getPriorReweighting.C), so the MC truth prior matches the unfolded data; see README for the pass order
	TH1::SetDefaultSumw2();
	TH2::SetDefaultSumw2();
	TH3::SetDefaultSumw2();

	// MC event weight = tree weight x GetTruthSumETSmearWeight(truth sumET) [x data/MC vz ratio if
	// usetotalcaloreweight] [x truth pT1-pT2 prior if useprior]. usetotalcaloreweight also switches on the
	// second-pass low-statistics gating. The totalcalo_et ratio is no longer applied (the sumET smear weight
	// handles the underlying event).
	TH1D *h_vz_ratio = nullptr;
	if (ismc && usetotalcaloreweight)
	{
		TFile *frw = TFile::Open("hists/centrality_mbd_reweight.root", "READ");
		if (!frw || frw->IsZombie())
		{
			std::cerr << "ERROR: cannot open hists/centrality_mbd_reweight.root for vz reweighting" << std::endl;
			std::exit(1);
		}
		h_vz_ratio = (TH1D *)frw->Get("h_vz_ratio");
		if (!h_vz_ratio)
		{
			std::cerr << "ERROR: missing h_vz_ratio in hists/centrality_mbd_reweight.root" << std::endl;
			std::exit(1);
		}
		h_vz_ratio->SetDirectory(nullptr);
		frw->Close();
	}

	// truth (pT1, pT2) prior weights, one TH2D per centrality class
	std::vector<TH2D *> h_prior_reweight;
	if (ismc && useprior)
	{
		TFile *fprior = TFile::Open("hists/prior_reweight.root", "READ");
		if (!fprior || fprior->IsZombie())
		{
			std::cerr << "ERROR: cannot open hists/prior_reweight.root for the pT1-pT2 prior reweighting" << std::endl;
			std::exit(1);
		}
		for (int ic = 0;; ic++)
		{
			TH2D *h = (TH2D *)fprior->Get(Form("h_prior_reweight_cent%d", ic));
			if (!h)
				break;
			h->SetDirectory(nullptr);
			h_prior_reweight.push_back(h);
		}
		fprior->Close();
		if (h_prior_reweight.empty())
		{
			std::cerr << "ERROR: no h_prior_reweight_cent%d histograms in hists/prior_reweight.root" << std::endl;
			std::exit(1);
		}
	}

	// nominal relative jet response (mean, std dev of pT_reco / pT_truth) per (truth pT bin, centrality) from
	// the first pass, needed to narrow the resolution for jer_smear < 0
	TH3D *h_jet_response_prev = nullptr;
	if (ismc && jer_smear < 0)
	{
		TFile *fjr = TFile::Open("hists/histMC.root", "READ");
		if (!fjr || fjr->IsZombie() || !fjr->Get("h_jet_response"))
		{
			std::cerr << "ERROR: jer_smear < 0 needs h_jet_response in hists/histMC.root (re-run the first MC pass)" << std::endl;
			std::exit(1);
		}
		h_jet_response_prev = (TH3D *)fjr->Get("h_jet_response");
		h_jet_response_prev->SetDirectory(nullptr);
		fjr->Close();
	}
	std::cout << "JES shift = " << jes_shift << ", JER smear = " << jer_smear << std::endl;
	TRandom3 jer_rng(918273u);
	// half-closure split: split_seed < 0 -> alternating entries (half = i % 2, the nominal split); split_seed >= 0 ->
	// each entry is assigned to half A or B at random (independent coin flip per entry, reproducible per seed).
	// Only the A/B histograms and responses depend on it; the full-sample response is unchanged.
	TRandom3 split_rng(split_seed >= 0 ? 7919u + (unsigned)split_seed : 1u);
	if (split_seed >= 0)
		std::cout << "random half-closure split, seed " << split_seed << std::endl;
	int nJerClipped = 0;

	// per-(gReco, gTrue, sample) raw MC statistics from the first pass, used to gate response.Fill() on the second pass
	TH3D *h_sample_counts_prev = nullptr;
	if (ismc && usetotalcaloreweight)
	{
		TFile *fprev = TFile::Open("hists/histMC.root", "READ");
		if (!fprev || fprev->IsZombie())
		{
			std::cerr << "ERROR: cannot open hists/histMC.root for the first-pass sample counts" << std::endl;
			std::exit(1);
		}
		h_sample_counts_prev = (TH3D *)fprev->Get("h_sample_counts");
		if (!h_sample_counts_prev)
		{
			std::cerr << "ERROR: missing h_sample_counts in hists/histMC.root" << std::endl;
			std::exit(1);
		}
		h_sample_counts_prev->SetDirectory(nullptr);
		fprev->Close();
	}

	// per truth cell: gated raw first-pass MC entries summed over its whole response column (all reco cells, samples)
	std::vector<double> colGatedCounts;
	if (h_sample_counts_prev)
	{
		int nx = h_sample_counts_prev->GetNbinsX(), ny = h_sample_counts_prev->GetNbinsY(), nz = h_sample_counts_prev->GetNbinsZ();
		colGatedCounts.assign(ny + 2, 0.);
		for (int iy = 1; iy <= ny; iy++)
			for (int ix = 1; ix <= nx; ix++)
				for (int iz = 1; iz <= nz; iz++)
				{
					double c = h_sample_counts_prev->GetBinContent(ix, iy, iz);
					if (c > sample_count_threshold)
						colGatedCounts[iy] += c;
				}
		int nDropped = 0;
		for (int iy = 1; iy < ny; iy++) // last bin is the fake bin, never dropped
			if (colGatedCounts[iy] > 0 && colGatedCounts[iy] < min_column_entries)
				nDropped++;
		std::cout << "truth columns with 0 < gated MC entries < " << min_column_entries << " (treated as outside phase space): " << nDropped << std::endl;
	}

	TFile *f = new TFile(infile.c_str());
	TTree *t = (TTree *)f->Get("tree");

	Short_t njetsdata;
	Int_t njetsmc;
	Float_t eta[10];
	Float_t phi[10];
	Float_t ptcalib[10];
	Float_t e[10];
	Float_t pt[10];
	Float_t time[10];
	Float_t mbdtime;
	Float_t mbdcharge;
	Int_t centbin_branch_data;
	Int_t centbin_branch_mc;
	Float_t totalcalo_et;
	Float_t vz;

	Int_t ntruthjets;
	Float_t trutheta[10];
	Float_t truthphi[10];
	Float_t truthe[10];
	Float_t truthpt[10];
	Float_t truth_sumet;
	Short_t sample;
	Double_t weight = 1.;

	t->SetBranchAddress("mbd_mean_time", &mbdtime);
	t->SetBranchAddress("mbd_charge_sum", &mbdcharge);
	t->SetBranchAddress("totalcalo_et", &totalcalo_et);
	t->SetBranchAddress("vz", &vz);

	if (!ismc)
	{
		t->SetBranchAddress("centbin", &centbin_branch_data);
		t->SetBranchAddress("nJetsSub_r04", &njetsdata);
		t->SetBranchAddress("jet_sub_r04_eta", &eta);
		t->SetBranchAddress("jet_sub_r04_phi", &phi);
		t->SetBranchAddress("jet_sub_r04_e", &e);
		t->SetBranchAddress("jet_sub_r04_pt", &pt);
		t->SetBranchAddress("jet_sub_r04_calib_pt", &ptcalib);
		t->SetBranchAddress("jet_sub_r04_time", &time);
	}

	if (ismc)
	{
		t->SetBranchAddress("centbin", &centbin_branch_mc);
		t->SetBranchAddress("nJetsReco_r04", &njetsmc);
		t->SetBranchAddress("jet_reco_r04_eta", &eta);
		t->SetBranchAddress("jet_reco_r04_phi", &phi);
		t->SetBranchAddress("jet_reco_r04_e", &e);
		t->SetBranchAddress("jet_reco_r04_pt", &pt);
		t->SetBranchAddress("jet_reco_r04_pt_calib", &ptcalib);

		t->SetBranchAddress("nJetsTruth_r04", &ntruthjets);
		t->SetBranchAddress("jet_truth_r04_eta", &trutheta);
		t->SetBranchAddress("jet_truth_r04_phi", &truthphi);
		t->SetBranchAddress("jet_truth_r04_pt", &truthpt);
		t->SetBranchAddress("totaltruth_et", &truth_sumet);
		if (!t->GetBranch("sample"))
		{
			std::cerr << "ERROR: tree has no 'sample' branch" << std::endl;
			std::exit(1);
		}
		t->SetBranchAddress("sample", &sample);
		t->SetBranchAddress("weight", &weight);
	}

	// make hists

	// log pt binning
	/*const int pt_N = 19;
	Float_t pt_bins[pt_N+1];
	float minVal = 5.5;
	float maxVal = 68;
	float alpha = pow(maxVal/minVal,1./pt_N);
	for(int i = 0; i < pt_N+1; i++){
	  pt_bins[i] = minVal*pow(alpha,i);
	  std::cout<<"Bin "<<i<<" "<<pt_bins[i]<<std::endl;
	  }*/

	// Dan binning
	const int pt_N = 19;
	Float_t pt_bins[pt_N + 1];
	float minVal = 5.5;
	float fixedBin = 14.; // this is a fixed pt1 bin we want
	int beforebins = 7;	  // this is the number of bins below the fixed bin value
	float alpha = pow(fixedBin / minVal, 1. / beforebins);
	float maxVal = minVal * TMath::Power(alpha, pt_N);

	for (int i = 0; i < pt_N + 1; i++)
	{
		pt_bins[i] = minVal * pow(alpha, i);
		std::cout << "Bin " << i << " " << pt_bins[i] << std::endl;
	}

	// three-tier pt phase space (truth -> reco -> measure), aligned to bin edges
	const float truth_leadpt_min = pt_bins[6];	  // ~12.2507
	const float truth_subpt_min = pt_bins[0];	  // ~5.5
	// reco tier no longer used for the selection (MC reco uses the measure tier, like data -- see the jet cuts)
	// const float reco_leadpt_min = pt_bins[9];	  // ~18.2836
	// const float reco_subpt_min = pt_bins[3];	  // ~8.20847
	const float measure_leadpt_min = pt_bins[10]; // ~20.8943
	const float measure_subpt_min = pt_bins[4];	  // ~9.38056

	// cent binning
	int cent_N = 4;
	Float_t cent_bins[] = {0, 1, 2, 3, 4};

	// xj binning
	int xj_N = pt_N;
	Float_t xj_bins[xj_N + 1];

	for (int i = 0; i < xj_N + 1; i++)
	{
		xj_bins[i] = pow(alpha, i - xj_N);
		std::cout << "xj bin " << xj_bins[i] << std::endl;
	}

	// dphi binning
	int dphi_N = 20;
	Float_t dphi_bins[dphi_N + 1];
	for (int i = 0; i < dphi_N + 1; i++)
	{
		dphi_bins[i] = i * (TMath::Pi() / dphi_N);
	}

	TH3F *h_dphi = new TH3F("h_dphi", "", dphi_N, dphi_bins, pt_N, pt_bins, cent_N, cent_bins);
	TH3F *h_xj = new TH3F("h_xj", "", xj_N, xj_bins, pt_N, pt_bins, cent_N, cent_bins);
	TH3F *h_pt1pt2 = new TH3F("h_pt1pt2", "", pt_N, pt_bins, pt_N, pt_bins, cent_N, cent_bins);

	TH1D *h_centrality = new TH1D("h_centrality", "", cent_N, -0.5, cent_N - 0.5);
	TH1D *h_mbd_charge_sum = new TH1D("h_mbd_charge_sum", "", 200, 0, 200);
	TH1D *h_totalcalo_et = new TH1D("h_totalcalo_et", "", 300, 0, 3000);
	TH1D *h_vz = new TH1D("h_vz", "", 120, -60, 60);
	// MC: nominal pT_reco / pT_truth of truth-matched reco jets (|eta_truth| < 0.7) vs truth pT and centrality,
	// filled before any JES/JER variation (used for jer_smear < 0)
	TH3D *h_jet_response = new TH3D("h_jet_response", ";p_{T}^{truth};p_{T}^{reco}/p_{T}^{truth};centrality", pt_N, 0, 1, 200, 0, 2, cent_N, 0, 1);
	{
		std::vector<double> ptb(pt_bins, pt_bins + pt_N + 1), rb(201), cb(cent_bins, cent_bins + cent_N + 1);
		for (int k = 0; k <= 200; k++)
			rb[k] = 0.01 * k;
		h_jet_response->SetBins(pt_N, ptb.data(), 200, rb.data(), cent_N, cb.data());
	}

	// per (truth pT bin, centrality): nominal mean and std dev of pT_reco / pT_truth, from the first pass
	std::vector<std::vector<double>> jrMean(cent_N, std::vector<double>(pt_N + 2, 1.)), jrSigma(cent_N, std::vector<double>(pt_N + 2, 0.));
	if (h_jet_response_prev)
		for (int ic = 0; ic < cent_N; ic++)
			for (int ib = 1; ib <= pt_N; ib++)
			{
				TH1D *hp = h_jet_response_prev->ProjectionY(Form("_jr_%d_%d", ic, ib), ib, ib, ic + 1, ic + 1);
				if (hp->GetEntries() > 10)
				{
					jrMean[ic][ib] = hp->GetMean();
					jrSigma[ic][ib] = hp->GetStdDev();
				}
				std::cout << "nominal jet response cent " << ic << " pT bin " << ib << ": mean " << jrMean[ic][ib] << " sigma " << jrSigma[ic][ib] << std::endl;
				delete hp;
			}

	// only filled in MC
	TH2D *hTrue2D[cent_N];
	TH2D *hMeas2D[cent_N];
	TH1D *hTrue1D[cent_N];
	TH1D *hMeas1D[cent_N];
	TH2D *hTrue2DA[cent_N];
	TH2D *hMeas2DA[cent_N];
	TH1D *hTrue1DA[cent_N];
	TH1D *hMeas1DA[cent_N];
	TH2D *hTrue2DB[cent_N];
	TH2D *hMeas2DB[cent_N];
	TH1D *hTrue1DB[cent_N];
	TH1D *hMeas1DB[cent_N];
	TH1D *hFake1D[cent_N];
	TH1D *hFake1DA[cent_N];
	TH1D *hFake1DB[cent_N];
	TH1D *h_counting[cent_N];
	TH3F *h_pt1pt2fake = new TH3F("h_pt1pt2fake", "", pt_N, pt_bins, pt_N, pt_bins, cent_N, cent_bins);

	std::vector<RooUnfoldResponse> response;
	response.reserve(nCentBins);
	std::vector<RooUnfoldResponse> responseA;
	responseA.reserve(nCentBins);
	std::vector<RooUnfoldResponse> responseB;
	responseB.reserve(nCentBins);

	int nGlobalBins = pt_N * pt_N;
	// extra truth-axis bin that absorbs fakes (reco dijets with no matching truth dijet), since
	// RooUnfoldResponse::Fake() doesn't work in our RooUnfold version; dropped after unfolding
	int fakeBin = nGlobalBins + 1;

	// raw (unweighted) MC counts per (gReco, gTrue) migration cell and per sample (sample = 0-8);
	// the last gTrue bin is the fake bin, so fakes get the same low-statistics gating as matched entries
	TH3D *h_sample_counts = new TH3D("h_sample_counts", "", nGlobalBins, 0.5, nGlobalBins + 0.5, nGlobalBins + 1, 0.5, nGlobalBins + 1.5, 9, -0.5, 8.5);

	for (int i = 0; i < cent_N; i++)
	{
		hTrue2D[i] = new TH2D(Form("hTrue2D%i", i), "Truth;x;y", pt_N, pt_bins, pt_N, pt_bins);
		hMeas2D[i] = new TH2D(Form("hMeas2D%i", i), "Measured;x;y", pt_N, pt_bins, pt_N, pt_bins);

		hTrue2DA[i] = new TH2D(Form("hTrue2DA%i", i), "Truth;x;y", pt_N, pt_bins, pt_N, pt_bins);
		hMeas2DA[i] = new TH2D(Form("hMeas2DA%i", i), "Measured;x;y", pt_N, pt_bins, pt_N, pt_bins);

		hTrue2DB[i] = new TH2D(Form("hTrue2DB%i", i), "Truth;x;y", pt_N, pt_bins, pt_N, pt_bins);
		hMeas2DB[i] = new TH2D(Form("hMeas2DB%i", i), "Measured;x;y", pt_N, pt_bins, pt_N, pt_bins);

		hTrue1D[i] = new TH1D(Form("hTrue1D%i", i), "Truth (flattened, last bin = fakes);global bin", nGlobalBins + 1, 0.5, nGlobalBins + 1.5);
		hTrue1DA[i] = new TH1D(Form("hTrue1DA%i", i), "Truth (flattened, last bin = fakes);global bin", nGlobalBins + 1, 0.5, nGlobalBins + 1.5);
		hTrue1DB[i] = new TH1D(Form("hTrue1DB%i", i), "Truth (flattened, last bin = fakes);global bin", nGlobalBins + 1, 0.5, nGlobalBins + 1.5);

		hMeas1D[i] = new TH1D(Form("hMeas1D%i", i), "Measured (flattened);global bin", nGlobalBins, 0.5, nGlobalBins + 0.5);
		hMeas1DA[i] = new TH1D(Form("hMeas1DA%i", i), "Measured (flattened);global bin", nGlobalBins, 0.5, nGlobalBins + 0.5);
		hMeas1DB[i] = new TH1D(Form("hMeas1DB%i", i), "Measured (flattened);global bin", nGlobalBins, 0.5, nGlobalBins + 0.5);

		hFake1D[i] = new TH1D(Form("hFake1D%i", i), "Fakes (flattened);global bin", nGlobalBins, 0.5, nGlobalBins + 0.5);
		hFake1DA[i] = new TH1D(Form("hFake1DA%i", i), "Fakes (flattened);global bin", nGlobalBins, 0.5, nGlobalBins + 0.5);
		hFake1DB[i] = new TH1D(Form("hFake1DB%i", i), "Fakes (flattened);global bin", nGlobalBins, 0.5, nGlobalBins + 0.5);

		response.emplace_back(hMeas1D[i], hTrue1D[i], Form("response%i", i), "2D response (flattened)");
		responseA.emplace_back(hMeas1DA[i], hTrue1DA[i], Form("responseA%i", i), "2D response (flattened)");
		responseB.emplace_back(hMeas1DB[i], hTrue1DB[i], Form("responseB%i", i), "2D response (flattened)");

		h_counting[i] = new TH1D(Form("h_counting%i", i), "", 8, 0.5, 8.5); // total events, pass cent, reco dijet, truth dijet, match dijet, unmatch reco, unmatch truth, matched but truth column dropped
	}

	int nentries = t->GetEntries();
	for (int i = 0; i < nentries; i++)
	{
		t->GetEntry(i);

		// drawn for every entry before any cut, so the assignment of an entry does not depend on the selection
		int half = (split_seed < 0) ? i % 2 : (split_rng.Rndm() < 0.5 ? 0 : 1);

		// event level cuts
		int centbin = FindCentBin(ismc ? (float)centbin_branch_mc : (float)centbin_branch_data);
		if (centbin < 0)
			continue;
		int njets = 0;
		if (ismc)
			njets = njetsmc;
		else
			njets = njetsdata;

		h_counting[centbin]->Fill(1);

		// apply the truth sumET smearing weight on top of the existing MC weight
		if (ismc)
			weight *= GetTruthSumETSmearWeight(truth_sumet);

		// event-level distributions for getCentralityReweighting.C (MC: tree x sumET weight, before the vz ratio,
		// so the first-pass vz ratio corrects exactly the weighted MC it is later multiplied onto)
		h_centrality->Fill(centbin, weight);
		h_mbd_charge_sum->Fill(mbdcharge, weight);
		h_totalcalo_et->Fill(totalcalo_et, weight);
		h_vz->Fill(vz, weight);

		if (ismc && usetotalcaloreweight)
			weight *= h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz));

		// truth (pT1, pT2) prior reweighting: the event weight is multiplied by the weight of its truth dijet
		// cell (same leading/subleading truth jets and truth dijet cuts as the matching below), applied here
		// at event level so the reco, truth, response, miss and fake fills of this event all carry it.
		// Events with no truth dijet keep weight 1 from this step.
		if (ismc && useprior && ntruthjets >= 2)
		{
			float pt1 = 0, phi1 = 0, eta1 = 0, pt2 = 0, phi2 = 0, eta2 = 0;
			for (int j = 0; j < ntruthjets; j++)
			{
				if (truthpt[j] > pt1)
				{
					pt2 = pt1; phi2 = phi1; eta2 = eta1;
					pt1 = truthpt[j]; phi1 = truthphi[j]; eta1 = trutheta[j];
				}
				else if (truthpt[j] > pt2)
				{
					pt2 = truthpt[j]; phi2 = truthphi[j]; eta2 = trutheta[j];
				}
			}
			float dPhiPrior = phi1 - phi2;
			while (dPhiPrior > TMath::Pi())
				dPhiPrior -= 2 * TMath::Pi();
			while (dPhiPrior < -TMath::Pi())
				dPhiPrior += 2 * TMath::Pi();
			if (pt2 >= truth_subpt_min && pt1 >= truth_leadpt_min && fabs(eta1) < 0.7 && fabs(eta2) < 0.7 &&
				fabs(dPhiPrior) > 3 * TMath::Pi() / 4 && centbin < (int)h_prior_reweight.size())
			{
				TH2D *hp = h_prior_reweight[centbin];
				// clamp to the histogram range so jets above the top pT edge use the last bin, not the overflow
				int ixp = std::min(std::max(hp->GetXaxis()->FindBin(pt1), 1), hp->GetNbinsX());
				int iyp = std::min(std::max(hp->GetYaxis()->FindBin(pt2), 1), hp->GetNbinsY());
				double wp = hp->GetBinContent(ixp, iyp);
				if (wp > 0)
					weight *= wp;
			}
		}

		// truth matching of each reco jet, nominal jet response, and the JES / JER systematic variations
		if (ismc)
		{
			for (int j = 0; j < njets; j++)
			{
				int jt = -1;
				float bestdR = 0.3;
				for (int k = 0; k < ntruthjets; k++)
				{
					float dphij = phi[j] - truthphi[k];
					while (dphij > TMath::Pi())
						dphij -= 2 * TMath::Pi();
					while (dphij < -TMath::Pi())
						dphij += 2 * TMath::Pi();
					float detaj = eta[j] - trutheta[k];
					float dRj = sqrt(dphij * dphij + detaj * detaj);
					if (dRj < bestdR)
					{
						bestdR = dRj;
						jt = k;
					}
				}
				if (jt < 0 || truthpt[jt] <= 0)
				{
					ptcalib[j] *= (1. + jes_shift);
					continue;
				}
				double ptt = truthpt[jt];
				if (fabs(trutheta[jt]) < 0.7)
					h_jet_response->Fill(ptt, ptcalib[j] / ptt, centbin, weight);

				double ptv = ptcalib[j];
				if (jer_smear > 0)
					ptv += jer_rng.Gaus(0, jer_smear * ptt);
				else if (jer_smear < 0)
				{
					int ib = std::min(std::max(h_jet_response->GetXaxis()->FindBin(ptt), 1), pt_N);
					double mu = jrMean[centbin][ib], sig = jrSigma[centbin][ib];
					double k2 = sig > 0 ? 1. - (jer_smear * jer_smear) / (sig * sig) : 1.;
					if (k2 < 0)
					{
						k2 = 0;
						nJerClipped++;
					}
					ptv = mu * ptt + (ptv - mu * ptt) * sqrt(k2);
				}
				ptcalib[j] = ptv + jes_shift * ptt;
			}
		}

		// loop through jets to get lead & sublead
		float leadpt = 0;
		float leadphi = 0;
		float leadtime = 999;
		float leadeta = 0;
		float subpt = 0;
		float subphi = 0;
		float subeta = 0;
		float subtime = 999;
		bool recodijet = false;

		if (njets >= 2)
		{
			for (int j = 0; j < njets; j++)
			{
				// jet level cuts

				if (ptcalib[j] > leadpt)
				{
					subpt = leadpt;
					subphi = leadphi;
					subeta = leadeta;
					subtime = leadtime;
					leadpt = ptcalib[j];
					leadphi = phi[j];
					leadeta = eta[j];
					leadtime = time[j];
				}
				else if (ptcalib[j] > subpt)
				{
					subpt = ptcalib[j];
					subphi = phi[j];
					subeta = eta[j];
					subtime = time[j];
				}
			}

			// jet time cuts for data only
			if (!(!ismc && (fabs(leadtime) > 6 || fabs(leadtime - subtime) > 3)))
			{

				// jet pt and eta cuts: the measure tier (set by the trigger turn-on) on both data and the MC
				// reconstructed simulation. The response's reco axis must match the data selection: with a looser
				// MC reco cut, the reco cells only MC can populate are measured zeros in data, and the Bayesian
				// iterations push down the truth that migrates into them (non-converging xJ shapes). MC reco
				// dijets below the measure cuts are therefore misses.
				float this_leadpt_min = measure_leadpt_min;
				float this_subpt_min = measure_subpt_min;
				if (leadpt >= this_leadpt_min && subpt >= this_subpt_min && fabs(leadeta) < 0.7 && fabs(subeta) < 0.7)
				{

					// check if back to back
					float dPhi = leadphi - subphi;
					while (dPhi > TMath::Pi())
						dPhi -= 2 * TMath::Pi();
					while (dPhi < -TMath::Pi())
						dPhi += 2 * TMath::Pi();
					h_dphi->Fill(dPhi, leadpt, centbin, weight);
					if (fabs(dPhi) > 3 * TMath::Pi() / 4) // backtoback
					{
						h_xj->Fill(subpt / leadpt, leadpt, centbin, weight);
						h_pt1pt2->Fill(subpt, leadpt, centbin, 0.5 * weight);
						h_pt1pt2->Fill(leadpt, subpt, centbin, 0.5 * weight);
						int ixReco = hMeas2D[centbin]->GetXaxis()->FindBin(leadpt);
						int iyReco = hMeas2D[centbin]->GetYaxis()->FindBin(subpt);
						int gReco = GlobalBin(ixReco, iyReco, pt_N);
						int gRecosym = GlobalBin(iyReco, ixReco, pt_N);

						if (!ismc) // fill data here, otherwise fill later in mc bit
						{
							hMeas2D[centbin]->Fill(leadpt, subpt, weight * 0.5);
							hMeas2D[centbin]->Fill(subpt, leadpt, weight * 0.5);
							hMeas1D[centbin]->Fill(gReco, weight * 0.5);
							hMeas1D[centbin]->Fill(gRecosym, weight * 0.5);
						}
						recodijet = true;
						h_counting[centbin]->Fill(2);
					}
				}
			}
		}

		// if MC then also run this for truth jets and see if those are matched to the reco jets
		if (ismc)
		{
			bool ismatch = false;
			bool swapmatch = false;
			bool truthdijet = false;
			float leadpttrue = 0;
			float leadphitrue = 0;
			float leadetatrue = 0;
			float subpttrue = 0;
			float subphitrue = 0;
			float subetatrue = 0;
			if (ntruthjets >= 2)
			{
				for (int j = 0; j < ntruthjets; j++)
				{
					if (truthpt[j] > leadpttrue)
					{
						subpttrue = leadpttrue;
						subphitrue = leadphitrue;
						subetatrue = leadetatrue;
						leadpttrue = truthpt[j];
						leadphitrue = truthphi[j];
						leadetatrue = trutheta[j];
					}
					else if (truthpt[j] > subpttrue)
					{
						subpttrue = truthpt[j];
						subphitrue = truthphi[j];
						subetatrue = trutheta[j];
					}
				}
				// truth jet cuts
				if (subpttrue >= truth_subpt_min && leadpttrue >= truth_leadpt_min && fabs(leadetatrue) < 0.7 && fabs(subetatrue) < 0.7)
				{
					// check if truth is back to back
					float dPhi = leadphitrue - subphitrue;
					while (dPhi > TMath::Pi())
						dPhi -= 2 * TMath::Pi();
					while (dPhi < -TMath::Pi())
						dPhi += 2 * TMath::Pi();

					if (fabs(dPhi) > 3 * TMath::Pi() / 4) // backtoback
					{
						// truth dijet
						truthdijet = true;
						h_counting[centbin]->Fill(3);

						// then check if matched to reco
						if (recodijet) // only match if the reco passes dijet cuts
						{
							// direct matching: lead reco - lead truth, sublead reco - sublead truth
							dPhi = leadphi - leadphitrue;
							while (dPhi > TMath::Pi())
								dPhi -= 2 * TMath::Pi();
							while (dPhi < -TMath::Pi())
								dPhi += 2 * TMath::Pi();
							float deta = leadeta - leadetatrue;
							float dR = sqrt(dPhi * dPhi + deta * deta);
							bool leadmatchlead = (dR < 0.3);

							dPhi = subphi - subphitrue;
							while (dPhi > TMath::Pi())
								dPhi -= 2 * TMath::Pi();
							while (dPhi < -TMath::Pi())
								dPhi += 2 * TMath::Pi();
							deta = subeta - subetatrue;
							dR = sqrt(dPhi * dPhi + deta * deta);
							bool submatchsub = (dR < 0.3);

							// swapped matching: lead reco - sublead truth, sublead reco - lead truth
							dPhi = leadphi - subphitrue;
							while (dPhi > TMath::Pi())
								dPhi -= 2 * TMath::Pi();
							while (dPhi < -TMath::Pi())
								dPhi += 2 * TMath::Pi();
							deta = leadeta - subetatrue;
							dR = sqrt(dPhi * dPhi + deta * deta);
							bool leadmatchsub = (dR < 0.3);

							dPhi = subphi - leadphitrue;
							while (dPhi > TMath::Pi())
								dPhi -= 2 * TMath::Pi();
							while (dPhi < -TMath::Pi())
								dPhi += 2 * TMath::Pi();
							deta = subeta - leadetatrue;
							dR = sqrt(dPhi * dPhi + deta * deta);
							bool submatchlead = (dR < 0.3);

							if (leadmatchlead && submatchsub)
							{
								ismatch = true; // lead reco matches lead truth, sublead reco matches sublead truth
								h_counting[centbin]->Fill(4);
							}
							else if (leadmatchsub && submatchlead)
							{
								ismatch = true; // lead reco matches sublead truth, sublead reco matches lead truth
								swapmatch = true;
								h_counting[centbin]->Fill(4);
							}
						}
					}
				}
			}
			// now depending on if we have reco/truth/matched dijets fill response

			// get global binning
			int ixReco = hMeas2D[centbin]->GetXaxis()->FindBin(leadpt);
			int iyReco = hMeas2D[centbin]->GetYaxis()->FindBin(subpt);
			int gReco = GlobalBin(ixReco, iyReco, pt_N);
			int gRecosym = GlobalBin(iyReco, ixReco, pt_N);

			int ixTrue = hTrue2D[centbin]->GetXaxis()->FindBin(leadpttrue);
			int iyTrue = hTrue2D[centbin]->GetYaxis()->FindBin(subpttrue);
			int gTrue = GlobalBin(ixTrue, iyTrue, pt_N);
			int gTruesym = GlobalBin(iyTrue, ixTrue, pt_N);

			// on the second pass, only trust a (gReco, gTrue) migration cell for response training if the
			// first pass saw more than sample_count_threshold raw MC entries in that cell for this sample
			auto passCell = [&](int greco, int gtrue) -> bool
			{
				return !usetotalcaloreweight ||
					   h_sample_counts_prev->GetBinContent(
						   h_sample_counts_prev->GetXaxis()->FindBin(greco),
						   h_sample_counts_prev->GetYaxis()->FindBin(gtrue),
						   h_sample_counts_prev->GetZaxis()->FindBin(sample)) > sample_count_threshold;
			};

			// truth cell is inside the unfolding phase space only if its response column has enough gated MC.
			// The column counts are symmetric under (pT1, pT2) swap, so gTrue and gTruesym give the same answer.
			auto trustedColumn = [&](int gtrue) -> bool
			{
				return colGatedCounts.empty() ||
					   colGatedCounts[h_sample_counts_prev->GetYaxis()->FindBin(gtrue)] >= min_column_entries;
			};
			bool truthInPhaseSpace = truthdijet && trustedColumn(gTrue);

			// fakes migrate from their reco cell into the extra fake truth bin; the response and the
			// closure measured/truth histograms are gated per cell like matched entries, while
			// hFake1D/h_pt1pt2fake keep all fakes for diagnostics
			auto fillFake = [&]()
			{
				h_sample_counts->Fill(gReco, fakeBin, sample);
				h_sample_counts->Fill(gRecosym, fakeBin, sample);
				hFake1D[centbin]->Fill(gReco, weight * 0.5);
				hFake1D[centbin]->Fill(gRecosym, weight * 0.5);
				h_pt1pt2fake->Fill(leadpt, subpt, centbin, weight * 0.5);
				h_pt1pt2fake->Fill(subpt, leadpt, centbin, weight * 0.5);
				if (half == 0)
				{
					hFake1DA[centbin]->Fill(gReco, weight * 0.5);
					hFake1DA[centbin]->Fill(gRecosym, weight * 0.5);
				}
				else
				{
					hFake1DB[centbin]->Fill(gReco, weight * 0.5);
					hFake1DB[centbin]->Fill(gRecosym, weight * 0.5);
				}

				auto fillFakeCell = [&](bool pass, int greco, float recox, float recoy,
										TH2D *hMeas2, TH1D *hMeas1, TH1D *hTrue1, RooUnfoldResponse &resp)
				{
					if (!pass)
						return;
					hMeas2->Fill(recox, recoy, weight * 0.5);
					hMeas1->Fill(greco, weight * 0.5);
					hTrue1->Fill(fakeBin, weight * 0.5);
					resp.Fill(greco, fakeBin, weight * 0.5);
				};
				bool passReco = passCell(gReco, fakeBin);
				bool passRecosym = passCell(gRecosym, fakeBin);

				fillFakeCell(passReco, gReco, leadpt, subpt, hMeas2D[centbin], hMeas1D[centbin], hTrue1D[centbin], response[centbin]);
				fillFakeCell(passRecosym, gRecosym, subpt, leadpt, hMeas2D[centbin], hMeas1D[centbin], hTrue1D[centbin], response[centbin]);
				if (half == 0)
				{
					fillFakeCell(passReco, gReco, leadpt, subpt, hMeas2DA[centbin], hMeas1DA[centbin], hTrue1DA[centbin], responseA[centbin]);
					fillFakeCell(passRecosym, gRecosym, subpt, leadpt, hMeas2DA[centbin], hMeas1DA[centbin], hTrue1DA[centbin], responseA[centbin]);
				}
				else
				{
					fillFakeCell(passReco, gReco, leadpt, subpt, hMeas2DB[centbin], hMeas1DB[centbin], hTrue1DB[centbin], responseB[centbin]);
					fillFakeCell(passRecosym, gRecosym, subpt, leadpt, hMeas2DB[centbin], hMeas1DB[centbin], hTrue1DB[centbin], responseB[centbin]);
				}
			};

			// std::cout<<"is reco "<<recodijet<<" is truth "<<truthdijet<<" Match? "<<ismatch<<std::endl;
			if (ismatch && !truthInPhaseSpace)
			{
				// matched, but the truth cell is outside the unfolding phase space: the reco dijet is a fake
				fillFake();
				h_counting[centbin]->Fill(7);
			}
			else if (ismatch)
			{
				// the event fills two (reco, truth) migration cells: (lead,sub) reco with its matched truth
				// ordering, and the symmetrized (sub,lead) reco with the opposite. If swapmatch, the reco
				// lead/sublead pt bin actually corresponds to the truth sublead/lead pt bin.
				// Each cell, and the measured/truth histograms used in the closure test, is only filled if
				// that cell passes the low-statistics gating, so the closure MC matches the response.
				int gTrueForReco = swapmatch ? gTruesym : gTrue;
				int gTrueForRecosym = swapmatch ? gTrue : gTruesym;
				float pt1TrueForReco = swapmatch ? subpttrue : leadpttrue;
				float pt2TrueForReco = swapmatch ? leadpttrue : subpttrue;

				// raw (unweighted) per-sample migration-cell statistics, filled once per event
				h_sample_counts->Fill(gReco, gTrueForReco, sample);
				h_sample_counts->Fill(gRecosym, gTrueForRecosym, sample);

				auto fillCell = [&](bool pass, int greco, int gtrue, float recox, float recoy, float truex, float truey,
									TH2D *hMeas2, TH2D *hTrue2, TH1D *hMeas1, TH1D *hTrue1, RooUnfoldResponse &resp)
				{
					if (!pass)
						return;
					hMeas2->Fill(recox, recoy, weight * 0.5);
					hTrue2->Fill(truex, truey, weight * 0.5);
					hMeas1->Fill(greco, weight * 0.5);
					hTrue1->Fill(gtrue, weight * 0.5);
					resp.Fill(greco, gtrue, weight * 0.5);
				};

				bool passReco = passCell(gReco, gTrueForReco);
				bool passRecosym = passCell(gRecosym, gTrueForRecosym);

				fillCell(passReco, gReco, gTrueForReco, leadpt, subpt, pt1TrueForReco, pt2TrueForReco,
						 hMeas2D[centbin], hTrue2D[centbin], hMeas1D[centbin], hTrue1D[centbin], response[centbin]);
				fillCell(passRecosym, gRecosym, gTrueForRecosym, subpt, leadpt, pt2TrueForReco, pt1TrueForReco,
						 hMeas2D[centbin], hTrue2D[centbin], hMeas1D[centbin], hTrue1D[centbin], response[centbin]);

				if (half == 0)
				{
					fillCell(passReco, gReco, gTrueForReco, leadpt, subpt, pt1TrueForReco, pt2TrueForReco,
							 hMeas2DA[centbin], hTrue2DA[centbin], hMeas1DA[centbin], hTrue1DA[centbin], responseA[centbin]);
					fillCell(passRecosym, gRecosym, gTrueForRecosym, subpt, leadpt, pt2TrueForReco, pt1TrueForReco,
							 hMeas2DA[centbin], hTrue2DA[centbin], hMeas1DA[centbin], hTrue1DA[centbin], responseA[centbin]);
				}
				else
				{
					fillCell(passReco, gReco, gTrueForReco, leadpt, subpt, pt1TrueForReco, pt2TrueForReco,
							 hMeas2DB[centbin], hTrue2DB[centbin], hMeas1DB[centbin], hTrue1DB[centbin], responseB[centbin]);
					fillCell(passRecosym, gRecosym, gTrueForRecosym, subpt, leadpt, pt2TrueForReco, pt1TrueForReco,
							 hMeas2DB[centbin], hTrue2DB[centbin], hMeas1DB[centbin], hTrue1DB[centbin], responseB[centbin]);
				}
			}

			else if (truthdijet && !truthInPhaseSpace) // unmatched truth outside the unfolding phase space: no miss
			{
				if (recodijet)
				{
					fillFake();
					h_counting[centbin]->Fill(5);
				}
			}
			else if (truthdijet) // umatched truth dijet is miss
			{
				hTrue2D[centbin]->Fill(leadpttrue, subpttrue, weight * 0.5);
				hTrue2D[centbin]->Fill(subpttrue, leadpttrue, weight * 0.5);
				hTrue1D[centbin]->Fill(gTrue, weight * 0.5);
				hTrue1D[centbin]->Fill(gTruesym, weight * 0.5);
				response[centbin].Miss(gTrue, weight * 0.5);
				response[centbin].Miss(gTruesym, weight * 0.5);
				// std::cout<<"Filling miss"<<std::endl;
				h_counting[centbin]->Fill(6);

				if (half == 0)
				{
					hTrue2DA[centbin]->Fill(leadpttrue, subpttrue, weight * 0.5);
					hTrue2DA[centbin]->Fill(subpttrue, leadpttrue, weight * 0.5);
					hTrue1DA[centbin]->Fill(gTrue, weight * 0.5);
					hTrue1DA[centbin]->Fill(gTruesym, weight * 0.5);
					responseA[centbin].Miss(gTrue, weight * 0.5);
					responseA[centbin].Miss(gTruesym, weight * 0.5);
				}
				else
				{
					hTrue2DB[centbin]->Fill(leadpttrue, subpttrue, weight * 0.5);
					hTrue2DB[centbin]->Fill(subpttrue, leadpttrue, weight * 0.5);
					hTrue1DB[centbin]->Fill(gTrue, weight * 0.5);
					hTrue1DB[centbin]->Fill(gTruesym, weight * 0.5);
					responseB[centbin].Miss(gTrue, weight * 0.5);
					responseB[centbin].Miss(gTruesym, weight * 0.5);
				}

				if (recodijet) // if there's also a reco dijet and they are just unmatched this is also a fake
				{
					fillFake();
					h_counting[centbin]->Fill(5);
				}
			}
			else if (recodijet) // no truth dijet but there is a reco, this is a fake
			{
				fillFake();
				h_counting[centbin]->Fill(5);
			}
		}
	}

	TFile *fout = new TFile(outfile.c_str(), "RECREATE");
	h_dphi->Write();
	h_xj->Write();
	h_pt1pt2->Write();
	h_centrality->Write();
	h_mbd_charge_sum->Write();
	h_totalcalo_et->Write();
	h_vz->Write();
	h_jet_response->Write();
	h_sample_counts->Write();

	for (int i = 0; i < cent_N; i++)
	{
		hTrue2D[i]->Write();
		hMeas2D[i]->Write();

		hTrue1D[i]->Write();
		hMeas1D[i]->Write();
		hFake1D[i]->Write();

		response[i].Write();
		h_counting[i]->Write();

		hTrue2DA[i]->Write();
		hMeas2DA[i]->Write();

		hTrue1DA[i]->Write();
		hMeas1DA[i]->Write();
		hFake1DA[i]->Write();

		responseA[i].Write();

		hTrue2DB[i]->Write();
		hMeas2DB[i]->Write();

		hTrue1DB[i]->Write();
		hMeas1DB[i]->Write();
		hFake1DB[i]->Write();

		responseB[i].Write();
	}

	h_pt1pt2fake->Write();

	if (jer_smear < 0 && nJerClipped > 0)
		std::cout << "WARNING: " << nJerClipped << " jets had |jer_smear| >= nominal resolution; their residual was set to the mean response" << std::endl;
}
