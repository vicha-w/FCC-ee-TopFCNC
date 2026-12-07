#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "TCanvas.h"
#include "TH1D.h"
#include "Math/Vector4D.h"
#include "TStyle.h"
#include "TMath.h"
#include "TRef.h"

using namespace ROOT;
using namespace ROOT::VecOps;
using namespace TMath;

const double ELECTRON_MASS = 0.00051099895;
const double MUON_MASS = 0.105658;

RVecI convert_to_onehot(const int vecsize, const RVec<int> indices)
{
    RVecI res(vecsize);
    for (int j=0; j < vecsize; j++) res[j] = 0;
    for (int j=0; j < indices.size(); j++) res[indices[j]] = 1;
    return res;
}

float InvariantMass2(const float b_pt, const float b_eta, const float b_phi, const float b_mass, 
    const float d_pt, const float d_eta, const float d_phi, const float d_mass
)
{
    ROOT::Math::PtEtaPhiMVector b_vec(b_pt, b_eta, b_phi, b_mass);
    ROOT::Math::PtEtaPhiMVector d_vec(d_pt, d_eta, d_phi, d_mass);
    auto bd_vec = b_vec + d_vec;
    return bd_vec.M();
}

float InvariantMass3(const float b_pt, const float b_eta, const float b_phi, const float b_mass, 
    const float d_pt, const float d_eta, const float d_phi, const float d_mass,
    const float l_pt, const float l_eta, const float l_phi, const float l_mass
)
{
    ROOT::Math::PtEtaPhiMVector b_vec(b_pt, b_eta, b_phi, b_mass);
    ROOT::Math::PtEtaPhiMVector d_vec(d_pt, d_eta, d_phi, d_mass);
    ROOT::Math::PtEtaPhiMVector l_vec(l_pt, l_eta, l_phi, l_mass);
    auto bdl_vec = b_vec + d_vec + l_vec;
    return bdl_vec.M();
}

float InvariantMassVec(const RVecF b_pt, const RVecF b_eta, const RVecF b_phi, const RVecF b_mass)
{
    ROOT::Math::PtEtaPhiMVector res(0, 0, 0, 0);
    for (int i=0; i<b_pt.size(); i++) res += ROOT::Math::PtEtaPhiMVector(b_pt[i], b_eta[i], b_phi[i], b_mass[i]);
    return res.M();
}

float deltaR_bl_q(const float b_pt, const float b_eta, const float b_phi, const float b_mass, 
    const float l_pt, const float l_eta, const float l_phi, const float l_mass,
    const float q_eta, const float q_phi
)
{
    ROOT::Math::PtEtaPhiMVector b_vec(b_pt, b_eta, b_phi, b_mass);
    ROOT::Math::PtEtaPhiMVector l_vec(l_pt, l_eta, l_phi, l_mass);
    auto bl_vec = b_vec + l_vec;
    return DeltaR(bl_vec.Eta(), q_eta, bl_vec.Phi(), q_phi);
}

int match_bl(const RVecF b_eta, const RVecF b_phi,
    const float l_eta, const float l_phi
)
{
    float deltaR = 999;
    int chosen = -1;
    for (int i=0; i<b_phi.size(); i++)
    {
        float deltaR_cache = DeltaR(b_eta[i], l_eta, b_phi[i], l_phi);
        if (deltaR_cache < deltaR)
        {
            deltaR = deltaR_cache;
            chosen = i;
        }
    }
    return chosen;
}

float collinear_mass(const float pt_vis, const float phi_vis, const float mass_vis, const float met, const float met_phi)
{
    float pt_nu_est = met * (TMath::Cos(met_phi)*TMath::Cos(phi_vis) + TMath::Sin(met_phi)*TMath::Sin(phi_vis));
    float x_tau_vis = pt_vis / (pt_vis + pt_nu_est);
    //printf("%7.3f %7.3f %7.3f %7.3f %7.3f %7.3f %7.3f\n", met, met_phi, phi_vis, pt_nu_est/met, pt_nu_est, pt_vis, x_tau_vis);
    return mass_vis / TMath::Abs(x_tau_vis);
}

float transverse_mass(const float pt1, const float pt2, const float phi1, const float phi2, const float m1, const float m2)
{
    float et1 = TMath::Sqrt(m1*m1 + pt1*pt1);
    float et2 = TMath::Sqrt(m2*m2 + pt2*pt2);
    float pt1pt2 = pt1*pt2*TMath::Cos(phi1-phi2);

    return TMath::Sqrt(m1*m1 + m2*m2 + 2*(et1*et2 - pt1pt2));
}

float transverse_mass3(const float pt1, const float pt2, const float pt3, const float phi1, const float phi2, const float phi3, const float m1, const float m2, const float m3)
{
    float et1 = TMath::Sqrt(m1*m1 + pt1*pt1);
    float et2 = TMath::Sqrt(m2*m2 + pt2*pt2);
    float et3 = TMath::Sqrt(m3*m3 + pt3*pt3);
    float pt1pt2 = pt1*pt2*TMath::Cos(phi1-phi2);
    float pt1pt3 = pt1*pt3*TMath::Cos(phi1-phi3);
    float pt2pt3 = pt2*pt3*TMath::Cos(phi2-phi3);

    return TMath::Sqrt(m1*m1 + m2*m2 + m3*m3 + 2*(et1*et2 + et1*et3 + et2*et3 - pt1pt2 - pt1pt3 - pt2pt3));
}

float assumption_mass(const float pt1, const float pt2, const float pt3, const float eta1, const float eta2, const float eta3, const float mass1, const float mass2, const float mass3, const float pt_top, const float eta_top)
{
    float e1 = TMath::Sqrt(pt1*pt1*TMath::CosH(eta1)*TMath::CosH(eta1) + mass1*mass1);
    float e2 = TMath::Sqrt(pt2*pt2*TMath::CosH(eta2)*TMath::CosH(eta2) + mass2*mass2);
    float e3 = TMath::Sqrt(pt3*pt3*TMath::CosH(eta3)*TMath::CosH(eta3) + mass3*mass3);
    float mass_top_squared = (e1+e2+e3)*(e1+e2+e3) - pt_top*pt_top*TMath::CosH(eta_top)*TMath::CosH(eta_top);
    return TMath::Sqrt(mass_top_squared);
}

int match_qbb(const RVecF q_eta, const RVecF q_phi, const RVecF b_pt, const RVecF b_eta, const RVecF b_phi, const RVecF b_mass, const int b1_index, const int b2_index)
{
    ROOT::Math::PtEtaPhiMVector b1_vec(b_pt[b1_index], b_eta[b1_index], b_phi[b1_index], b_mass[b1_index]);
    ROOT::Math::PtEtaPhiMVector b2_vec(b_pt[b2_index], b_eta[b2_index], b_phi[b2_index], b_mass[b2_index]);
    auto bb_vec = b1_vec + b2_vec;

    float deltaR = 999;
    int chosen = -1;
    for (int i=0; i<q_eta.size(); i++)
    {
        float deltaR_cache = DeltaR(q_eta[i], bb_vec.Eta(), q_phi[i], bb_vec.Phi());
        if (deltaR_cache < deltaR)
        {
            deltaR = deltaR_cache;
            chosen = i;
        }
    }
    return chosen;
}

int match_qll(const RVecF q_eta, const RVecF q_phi,
    const float l1_pt, const float l1_eta, const float l1_phi, const float l1_mass,
    const float l2_pt, const float l2_eta, const float l2_phi, const float l2_mass
)
{
    ROOT::Math::PtEtaPhiMVector l1_vec(l1_pt, l1_eta, l1_phi, l1_mass);
    ROOT::Math::PtEtaPhiMVector l2_vec(l2_pt, l2_eta, l2_phi, l2_mass);
    auto ll_vec = l1_vec + l2_vec;

    float deltaR = 999;
    int chosen = -1;
    for (int i=0; i<q_eta.size(); i++)
    {
        float deltaR_cache = DeltaR(q_eta[i], ll_vec.Eta(), q_phi[i], ll_vec.Phi());
        if (deltaR_cache < deltaR)
        {
            deltaR = deltaR_cache;
            chosen = i;
        }
    }
    return chosen;
}

RVec<bool> is_inrange(const RVecF obj_eta, const RVecF obj_phi, const RVecF target_eta, const RVecF target_phi, const float DeltaR_limit=0.4)
{
    RVec<bool> res(obj_eta.size());
    for (int i=0; i<obj_eta.size(); i++) 
    {
        res[i] = false;
        float deltaR_ij;
        for (int j=0; j<target_eta.size(); j++)
        {
            deltaR_ij = DeltaR(target_eta[j], obj_eta[i], target_phi[j], obj_phi[i]);
            if (deltaR_ij < DeltaR_limit)
            {
                res[i] = true;
                break;
            }
        }
    }
    return res;
}

RVec<RVec<int>> sort_b_from_3b(const RVecF b_eta, const RVecF b_phi)
{
    RVec<RVec<int>> res(3);
    res[0].reserve(1); // index of the lone b jet
    res[1].reserve(3); // one-hot
    res[2].reserve(2); // indices of the b jet pair

    if (b_eta.size() != 3) return res;

    float deltaR = 999;
    auto idx_cmb = Combinations(b_eta, 2);
    int bb_1 = 0;
    int bb_2 = 0;
    for (int i = 0; i < idx_cmb[0].size(); i++)
    {
        const auto i1 = idx_cmb[0][i];
        const auto i2 = idx_cmb[1][i];
        float deltaR_cache = DeltaR(b_eta[i1], b_eta[i2], b_phi[i1], b_phi[i2]);
        if (deltaR > deltaR_cache)
        {
            deltaR = deltaR_cache;
            bb_1 = i1;
            bb_2 = i2;
        }
    }
    //res[1].emplace_back(bb_1);
    //res[1].emplace_back(bb_2);
    for (int i = 0; i < b_eta.size(); i++) 
    {
        if ((i != bb_1) and (i != bb_2)) 
        {
            res[0].emplace_back(i);
            res[1].emplace_back(0);
        }
        else res[1].emplace_back(1);
    }
    res[2].emplace_back(bb_1);
    res[2].emplace_back(bb_2);
    return res;
}

RVec<RVec<int>> sort_b_from_3b(const RVecF b_pt, const RVecF b_eta, const RVecF b_phi, const RVecF b_mass, const float target_mass = 125)
{
    RVec<RVec<int>> res(3);
    res[0].reserve(1); // index of the lone b jet
    res[1].reserve(3); // one-hot
    res[2].reserve(2); // indices of the b jet pair

    if (b_eta.size() < 3) return res;

    float delta_mass = 999;
    auto idx_cmb = Combinations(b_eta, 2);
    int bb_1 = 0;
    int bb_2 = 0;
    for (int i = 0; i < idx_cmb[0].size(); i++)
    {
        const auto i1 = idx_cmb[0][i];
        const auto i2 = idx_cmb[1][i];
        TLorentzVector b1, b2;
        b1.SetPtEtaPhiM(b_pt[i1], b_eta[i1], b_phi[i1], b_mass[i1]);
        b2.SetPtEtaPhiM(b_pt[i2], b_eta[i2], b_phi[i2], b_mass[i2]);
        float delta_mass_cache = Abs(target_mass - (b1+b2).M());
        //printf("delta_mass_cache = %f\n", delta_mass_cache);
        if (delta_mass > delta_mass_cache)
        {
            delta_mass = delta_mass_cache;
            //printf("delta_mass = %f\n", delta_mass);
            bb_1 = i1;
            bb_2 = i2;
        }
    }
    //res[1].emplace_back(bb_1);
    //res[1].emplace_back(bb_2);
    for (int i = 0; i < b_eta.size(); i++) 
    {
        if ((i != bb_1) and (i != bb_2)) 
        {
            res[0].emplace_back(i);
            res[1].emplace_back(0);
        }
        else res[1].emplace_back(1);
    }
    res[2].emplace_back(bb_1);
    res[2].emplace_back(bb_2);
    //printf("bb = %d %d\n", bb_1, bb_2);
    return res;
}

int nearest_obj_deltaR(const RVecF obj_eta, const RVecF obj_phi, const int obj_skip)
{
    float deltaR = 999;
    int nearest_idx = -1;
    for (int i = 0; i < obj_eta.size(); i++)
    {
        if (i == obj_skip) continue;
        float deltaR_cache = DeltaR(obj_eta[obj_skip], obj_eta[i], obj_phi[obj_skip], obj_phi[i]);
        if (deltaR > deltaR_cache)
        {
            deltaR = deltaR_cache;
            nearest_idx = i;
        }
    }
    return nearest_idx;
}

int furthest_obj_deltaR(const RVecF obj_eta, const RVecF obj_phi, const int obj_skip)
{
    float deltaR = 0;
    int furthest_idx = -1;
    for (int i = 0; i < obj_eta.size(); i++)
    {
        if (i == obj_skip) continue;
        float deltaR_cache = DeltaR(obj_eta[obj_skip], obj_eta[i], obj_phi[obj_skip], obj_phi[i]);
        if (deltaR < deltaR_cache)
        {
            deltaR = deltaR_cache;
            furthest_idx = i;
        }
    }
    return furthest_idx;
}

RVec<RVec<int>> sort_l_from_3l(const RVecF e_eta, const RVecF e_phi, const RVecI e_charge, const RVecF m_eta, const RVecF m_phi, const RVecI m_charge)
{
    RVec<RVec<int>> res(6);
    res[0].reserve(1); // Electron single index
    res[1].reserve(1); // Muon single index
    res[2].reserve(e_charge.size()); // Electron pair one-hot
    res[3].reserve(m_charge.size()); // Muon pair one-hot
    res[4].reserve(2); // Electron indices
    res[5].reserve(2); // Muon indices

    int sum_charge = 0;
    int ll_odd_charge_idx = -1;
    bool ll_odd_charge_is_muon = true;
    for (int i = 0; i < e_charge.size(); i++) sum_charge += e_charge[i];
    for (int i = 0; i < m_charge.size(); i++) sum_charge += m_charge[i];

    if (e_charge.size() == 3)
    {
        for (int i = 0; i < 3; i++)
        {
            if (e_charge[i] == -sum_charge)
            {
                res[2].emplace_back(1);
                res[4].emplace_back(i);
                ll_odd_charge_idx = i;
            }
            else res[2].emplace_back(0);
        }
        int ll_even_charge_idx = nearest_obj_deltaR(e_eta, e_phi, ll_odd_charge_idx);
        res[4].emplace_back(ll_even_charge_idx);
        for (int i = 0; i < 3; i++) if ((i != ll_odd_charge_idx) and (i != ll_even_charge_idx)) res[0].emplace_back(i);
        res[1].emplace_back(-1);
        //res[5].emplace_back(-1);
        //res[5].emplace_back(-1);
    }
    else if (m_charge.size() == 3)
    {
        for (int i = 0; i < 3; i++)
        {
            if (m_charge[i] == -sum_charge)
            {
                res[3].emplace_back(1);
                res[5].emplace_back(i);
                ll_odd_charge_idx = i;
            }
            else res[3].emplace_back(0);
        }
        int ll_even_charge_idx = nearest_obj_deltaR(m_eta, m_phi, ll_odd_charge_idx);
        res[5].emplace_back(ll_even_charge_idx);
        for (int i = 0; i < 3; i++) if ((i != ll_odd_charge_idx) and (i != ll_even_charge_idx)) res[1].emplace_back(i);
        res[0].emplace_back(-1);
        //res[4].emplace_back(-1);
        //res[4].emplace_back(-1);
    }
    else if (m_charge.size() == 1)
    {
        res[0].emplace_back(-1);
        res[1].emplace_back(0);
        res[2].emplace_back(1);
        res[2].emplace_back(1);
        res[3].emplace_back(0);
        res[4].emplace_back(0);
        res[4].emplace_back(1);
        //res[5].emplace_back(-1);
        //res[5].emplace_back(-1);
    }
    else // e_charge.size() == 1
    {
        res[0].emplace_back(0);
        res[1].emplace_back(-1);
        res[2].emplace_back(0);
        res[3].emplace_back(1);
        res[3].emplace_back(1);
        //res[4].emplace_back(-1);
        //res[4].emplace_back(-1);
        res[5].emplace_back(0);
        res[5].emplace_back(1);
    }

    /*
    for (int i = 0; i < e_charge.size(); i++) 
    {
        if (e_charge[i] == -sum_charge) 
        {
            res[0].emplace_back(i);
            res[1].emplace_back(-1);
            ll_odd_charge_idx = i;
            ll_odd_charge_is_muon = false;
            break;
        }
    }
    if (ll_odd_charge_is_muon) for (int i = 0; i < m_charge.size(); i++) 
    {
        if (m_charge[i] == -sum_charge) 
        {
            res[0].emplace_back(-1);
            res[1].emplace_back(i);
            ll_odd_charge_idx = i;
            ll_odd_charge_is_muon = true;
            break;
        }
    }

    float deltaR = 999;
    int ll_even_charge_idx;
    if (ll_odd_charge_is_muon) ll_even_charge_idx = nearest_obj_deltaR(m_eta, m_phi, ll_odd_charge_idx);
    else ll_even_charge_idx = nearest_obj_deltaR(e_eta, e_phi, ll_odd_charge_idx);
    
    for (int i = 0; i < e_charge.size(); i++) 
    {
        if (ll_odd_charge_is_muon) res[2].emplace_back(0);
        else if ((i == ll_odd_charge_idx) or (i == ll_even_charge_idx)) res[2].emplace_back(1);
        else res[2].emplace_back(0);
    }
    for (int i = 0; i < m_charge.size(); i++) 
    {
        if (not ll_odd_charge_is_muon) res[3].emplace_back(0);
        else if ((i == ll_odd_charge_idx) or (i == ll_even_charge_idx)) res[3].emplace_back(1);
        else res[3].emplace_back(0);
    }

    if (ll_odd_charge_is_muon)
    {
        res[5].emplace_back(ll_odd_charge_idx);
        res[5].emplace_back(ll_even_charge_idx);
    }
    else
    {
        res[4].emplace_back(ll_odd_charge_idx);
        res[4].emplace_back(ll_even_charge_idx);
    }
    */

    return res;
}

RVec<RVec<int>> sort_l_from_1l_2e(const RVecF e_eta, const RVecF e_phi, const RVecI e_charge, const RVecF m_eta, const RVecF m_phi, const RVecI m_charge)
{
    RVec<RVec<int>> res(6);
    res[0].reserve(1); // Electron single index
    res[1].reserve(1); // Muon single index
    res[2].reserve(e_charge.size()); // Electron pair one-hot
    res[3].reserve(m_charge.size()); // Muon pair one-hot
    res[4].reserve(2); // Electron indices
    res[5].reserve(2); // Muon indices

    if (e_charge.size() == 2)
    {
        //res[0].emplace_back(-1);
        res[1].emplace_back(0);
        res[2].emplace_back(1);
        res[2].emplace_back(1);
        res[3].emplace_back(0);
        res[4].emplace_back(0);
        res[4].emplace_back(1);
        return res;
    }

    int sum_charge = 0;
    int ll_odd_charge_idx = -1;
    for (int i = 0; i < e_charge.size(); i++) sum_charge += e_charge[i];

    for (int i = 0; i < 3; i++)
    {
        if (e_charge[i] == -sum_charge)
        {
            res[2].emplace_back(1);
            res[4].emplace_back(i);
            ll_odd_charge_idx = i;
        }
        else res[2].emplace_back(0);
    }
    int ll_even_charge_idx = furthest_obj_deltaR(e_eta, e_phi, ll_odd_charge_idx);
    res[4].emplace_back(ll_even_charge_idx);
    for (int i = 0; i < 3; i++) if ((i != ll_odd_charge_idx) and (i != ll_even_charge_idx)) res[0].emplace_back(i);
    res[2][ll_even_charge_idx] = 1;
    //res[1].emplace_back(-1);

    return res;
}

float bb_mass(const RVec<RVec<int>> index, const RVecF b_pt, const RVecF b_eta, const RVecF b_phi, const RVecF b_mass)
{
    ROOT::Math::PtEtaPhiMVector res(0, 0, 0, 0);
    for (int i=0; i<=1; i++) res += ROOT::Math::PtEtaPhiMVector(b_pt[index[2][i]], b_eta[index[2][i]], b_phi[index[2][i]], b_mass[index[2][i]]);
    return res.M();
}

float bbq_mass(const RVec<RVec<int>> index, const RVecF b_pt, const RVecF b_eta, const RVecF b_phi, const RVecF b_mass, const float q_pt, const float q_eta, const float q_phi, const float q_mass)
{
    ROOT::Math::PtEtaPhiMVector res(0, 0, 0, 0);
    for (int i=0; i<=1; i++) res += ROOT::Math::PtEtaPhiMVector(b_pt[index[2][i]], b_eta[index[2][i]], b_phi[index[2][i]], b_mass[index[2][i]]);
    res += ROOT::Math::PtEtaPhiMVector(q_pt, q_eta, q_phi, q_mass);
    return res.M();
}

float bb_deltaR(const RVec<RVec<int>> index, const RVecF b_eta, const RVecF b_phi)
{
    return DeltaR(b_eta[index[2][0]], b_eta[index[2][1]], b_phi[index[2][0]], b_phi[index[2][1]]);
}

float bbq_deltaR(const RVec<RVec<int>> index, const RVecF b_pt, const RVecF b_eta, const RVecF b_phi, const float q_eta, const float q_phi)
{
    ROOT::Math::RhoEtaPhiVector bb(0, 0, 0);
    bb += ROOT::Math::RhoEtaPhiVector(b_pt[index[2][0]], b_eta[index[2][0]], b_phi[index[2][0]]);
    bb += ROOT::Math::RhoEtaPhiVector(b_pt[index[2][1]], b_eta[index[2][1]], b_phi[index[2][1]]);
    return DeltaR(bb.Eta(), bb.Phi(), q_eta, q_phi);
}

float ll_mass(const RVec<RVec<int>> index, const RVecF e_pt, const RVecF e_eta, const RVecF e_phi, const RVecF m_pt, const RVecF m_eta, const RVecF m_phi)
{
    if (index[4].size() == 2) return InvariantMass2(e_pt[index[4][0]], e_eta[index[4][0]], e_phi[index[4][0]], ELECTRON_MASS, e_pt[index[4][1]], e_eta[index[4][1]], e_phi[index[4][1]], ELECTRON_MASS);
    else if (index[5].size() == 2) return InvariantMass2(m_pt[index[5][0]], m_eta[index[5][0]], m_phi[index[5][0]], MUON_MASS, m_pt[index[5][1]], m_eta[index[5][1]], m_phi[index[5][1]], MUON_MASS);
    else return 0.;
}

float llq_mass(const RVec<RVec<int>> index, const RVecF e_pt, const RVecF e_eta, const RVecF e_phi, const RVecF m_pt, const RVecF m_eta, const RVecF m_phi, const float q_pt, const float q_eta, const float q_phi, const float q_mass)
{
    ROOT::Math::PtEtaPhiMVector res(0, 0, 0, 0);
    if (index[4].size() == 2) for (int i=0; i<2; i++) res += ROOT::Math::PtEtaPhiMVector(e_pt[index[4][i]], e_eta[index[4][i]], e_phi[index[4][i]], ELECTRON_MASS);
    else if (index[5].size() == 2) for (int i=0; i<2; i++) res += ROOT::Math::PtEtaPhiMVector(m_pt[index[5][i]], m_eta[index[5][i]], m_phi[index[5][i]], MUON_MASS);
    else return -1;

    res += ROOT::Math::PtEtaPhiMVector(q_pt, q_eta, q_phi, q_mass);
    return res.M();
}

float ll_deltaR(const RVec<RVec<int>> index, const RVecF e_eta, const RVecF e_phi, const RVecF m_eta, const RVecF m_phi)
{
    if (index[4].size() == 2) return DeltaR(e_eta[index[4][0]], e_eta[index[4][1]], e_phi[index[4][0]], e_phi[index[4][1]]);
    else if (index[5].size() == 2) return DeltaR(m_eta[index[5][0]], m_eta[index[5][1]], m_phi[index[5][0]], m_phi[index[5][1]]);
    else return 0.;
}

float llq_deltaR(const RVec<RVec<int>> index, const RVecF e_pt, const RVecF e_eta, const RVecF e_phi, const RVecF m_pt, const RVecF m_eta, const RVecF m_phi, const float q_eta, const float q_phi)
{
    ROOT::Math::RhoEtaPhiVector ll(0, 0, 0);
    if (index[4].size() == 2)
    {
        ll += ROOT::Math::RhoEtaPhiVector(e_pt[index[4][0]], e_eta[index[4][0]], e_phi[index[4][0]]);
        ll += ROOT::Math::RhoEtaPhiVector(e_pt[index[4][1]], e_eta[index[4][1]], e_phi[index[4][1]]);
    }
    else if (index[5].size() == 2)
    {
        ll += ROOT::Math::RhoEtaPhiVector(e_pt[index[4][0]], e_eta[index[4][0]], e_phi[index[4][0]]);
        ll += ROOT::Math::RhoEtaPhiVector(e_pt[index[4][1]], e_eta[index[4][1]], e_phi[index[4][1]]);
    }
    else return 0;
    return DeltaR(ll.Eta(), ll.Phi(), q_eta, q_phi);
}

bool filter_proper_3l(const RVecI e_charge, const RVecI m_charge)
{
    if (e_charge.size() + m_charge.size() != 3) return false;
    int sum_charge = 0;
    for (int i = 0; i < e_charge.size(); i++) sum_charge += e_charge[i];
    for (int i = 0; i < m_charge.size(); i++) sum_charge += m_charge[i];
    if ((sum_charge != 1) and (sum_charge != -1)) return false;

    if ((m_charge.size() == 3) or (e_charge.size() == 3)) return true;
    else if (m_charge.size() == 2) return m_charge[0] + m_charge[1] == 0;
    else return e_charge[0] + e_charge[1] == 0;
}

bool filter_proper_1l_2e(const RVecI e_charge, const RVecI m_charge)
{
    if (e_charge.size() + m_charge.size() != 3) return false;
    if (e_charge.size() < 2) return false;
    int e_sum_charge = 0;
    for (int i = 0; i < e_charge.size(); i++) e_sum_charge += e_charge[i];
    if ((e_sum_charge == 0) and (e_charge.size() == 2)) return true;
    if (((e_sum_charge == 1) or (e_sum_charge == -1)) and (e_charge.size() == 3)) return true;
    return false;
}

float get_nonpair_lepton_property(const RVec<RVec<int>> index, const RVecF e_vec, const RVecF m_vec)
{
    if (index[0][0] != -1) return e_vec[index[0][0]];
    else if (index[1][0] != -1) return m_vec[index[1][0]];
    else return 0.;
}

RVecF get_paired_lepton_property(const RVec<RVec<int>> index, const RVecF e_vec, const RVecF m_vec)
{
    RVecF res;
    if (index[4].size()==2)
    {
        res.emplace_back(e_vec[index[4][0]]);
        res.emplace_back(e_vec[index[4][1]]);
    }
    else if (index[5].size()==2)
    {
        res.emplace_back(m_vec[index[5][0]]);
        res.emplace_back(m_vec[index[5][1]]);
    }
    return res;
}

RVecI get_paired_lepton_property(const RVec<RVec<int>> index, const RVecI e_vec, const RVecI m_vec)
{
    RVecI res;
    if (index[4].size()==2)
    {
        res.emplace_back(e_vec[index[4][0]]);
        res.emplace_back(e_vec[index[4][1]]);
    }
    else if (index[5].size()==2)
    {
        res.emplace_back(m_vec[index[5][0]]);
        res.emplace_back(m_vec[index[5][1]]);
    }
    return res;
}

float get_value_from_index(const RVecF property, const int target)
{
    if (property.size() < target+1) return -1;
    return property[target];
}

int search_by_fuid(RVecI p_fuid, int target)
{
    for (int idx=0; idx < p_fuid.size(); idx++) if (p_fuid[idx] == target) return idx;
    return -1;
}

void search_decays(RVecI p_d1, RVecI p_d2, RVecI p_fuid, int start, int *target_1, int *target_2)
{
    int tracking = start;
    while (true)
    {
        if (p_d1[tracking] == p_d2[tracking]) tracking = search_by_fuid(p_fuid, p_d1[tracking]+1);
        else
        {
            *target_1 = search_by_fuid(p_fuid, p_d1[tracking]+1);
            *target_2 = search_by_fuid(p_fuid, p_d2[tracking]+1);
            return;
        }
    }
}

void search_decays_no_radiation(RVecI p_d1, RVecI p_d2, RVecI p_fuid, RVecI p_pid, int start, int *target_1, int *target_2)
{
    int tracking = start;
    while (true)
    {
        if (p_d1[tracking] == p_d2[tracking]) tracking = search_by_fuid(p_fuid, p_d1[tracking]+1);
        else
        {
            int cache_target_1 = search_by_fuid(p_fuid, p_d1[tracking]+1);
            int cache_target_2 = search_by_fuid(p_fuid, p_d2[tracking]+1);
            //printf("%d %d %d\n", p_pid[tracking], p_pid[cache_target_1], p_pid[cache_target_2]);
            if (p_pid[cache_target_1] == p_pid[tracking]) 
            {
                tracking = cache_target_1;
                continue;
            }
            else if (p_pid[cache_target_2] == p_pid[tracking]) 
            {
                tracking = cache_target_2;
                continue;
            }
            *target_1 = cache_target_1;
            *target_2 = cache_target_2;
            return;
        }
    }
}

RVec<int> get_scattering_index(const RVecI p_fuid, const RVecI p_pid, const RVecI p_m1, RVecI p_m2)
{
    RVec<int> hard_scattering_particles;
    RVec<int> scattering_particles;
    bool found_state = false;
    for (int i=0; i<p_m1.size(); i++)
    {
        //printf("%d %d %d\n", i, p_m1[i], p_m2[i]);
        if (p_m1[i] == 1 and p_m2[i] == 3) found_state = true;
        if (p_m1[i] == 1 and p_m2[i] == 3)
        {
            hard_scattering_particles.emplace_back(i);
            continue;
        }
        if (found_state) if (p_m1[i] != 1 or p_m2[i] != 3) break;
    }
    //for (int i=0; i<hard_scattering_particles.size(); i++) printf("%d ", hard_scattering_particles[i]);
    //printf("\n");
    //printf("---\n");

    for (int i=0; i<hard_scattering_particles.size(); i++)
    {
        if (abs(p_pid[hard_scattering_particles[i]]) == 11) scattering_particles.emplace_back(hard_scattering_particles[i]);
    }
    //if (scattering_particles.size() == 2) printf("%d %d\n", scattering_particles[0], scattering_particles[1]);
    return scattering_particles;
}

RVec<int> decay_particle_index_v2(const RVecI p_fuid, const RVecI p_pid, const RVecI p_m1, RVecI p_m2, RVecI p_d1, RVecI p_d2)
{
    RVecI hard_process_particles;
    bool found_state = false;
    for (int i=0; i<p_m1.size(); i++)
    {
        if (p_m1[i] == 1 and p_m2[i] == 3) found_state = true;
        if (p_m1[i] == 1 and p_m2[i] == 3)
        {
            hard_process_particles.emplace_back(i);
            continue;
        }
        if (found_state) if (p_m1[i] != 1 or p_m2[i] != 3) break;
    }

    int t1_index = -1;
    int t2_index = -1;
    int not_t_index = -1;
    for (int i=0; i<hard_process_particles.size(); i++)
    {
        if (abs(p_pid[hard_process_particles[i]]) == 6 and t1_index == -1) t1_index = hard_process_particles[i];
        else if (abs(p_pid[hard_process_particles[i]]) == 6 and t1_index != -1) t2_index = hard_process_particles[i];
        else if (abs(p_pid[hard_process_particles[i]]) < 10) not_t_index = hard_process_particles[i];
    }

    int run_index;
    if (t1_index == -1) return RVec<int>(0);
    else if ((t1_index != -1) and (t2_index == -1))
    {
        RVec<int> res;
        res.reserve(5);
        res.emplace_back(t1_index);
        run_index = t1_index;
        int search_target = -1;
        while (true)
        {
            if (p_d1[run_index] == p_d2[run_index])
            {
                search_target = p_d1[run_index] + 1;
                run_index = search_by_fuid(p_fuid, search_target);
            }
            else
            {
                int t1_decay_1 = search_by_fuid(p_fuid, p_d1[run_index]+1);
                int t1_decay_2 = search_by_fuid(p_fuid, p_d2[run_index]+1);

                search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, run_index, &t1_decay_1, &t1_decay_2);

                if (abs(p_pid[t1_decay_1]) == 24)
                {
                    int t1_decay_11, t1_decay_12;
                    search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, t1_decay_1, &t1_decay_11, &t1_decay_12);
                    res.emplace_back(t1_decay_2);
                    res.emplace_back(t1_decay_11);
                    res.emplace_back(t1_decay_12);
                }
                else if (abs(p_pid[t1_decay_2]) == 24)
                {
                    int t1_decay_21, t1_decay_22;
                    search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, t1_decay_2, &t1_decay_21, &t1_decay_22);
                    res.emplace_back(t1_decay_1);
                    res.emplace_back(t1_decay_21);
                    res.emplace_back(t1_decay_22);
                }
                break;
            }
        }
        res.emplace_back(not_t_index);
        return res;
    }
    else
    {
        RVec<int> res;
        res.reserve(8);
        run_index = t1_index;
        int search_target = -1;
        int t1_decay_1, t1_decay_2, t2_decay_1, t2_decay_2;
        while (true)
        {
            if (p_d1[run_index] == p_d2[run_index])
            {
                search_target = p_d1[run_index] + 1;
                run_index = search_by_fuid(p_fuid, search_target);
            }
            else
            {
                t1_decay_1 = search_by_fuid(p_fuid, p_d1[run_index]+1);
                t1_decay_2 = search_by_fuid(p_fuid, p_d2[run_index]+1);
                if ((abs(p_pid[t1_decay_1])==6)) run_index = t1_decay_1;
                else if ((abs(p_pid[t1_decay_2])==6)) run_index = t1_decay_2;
                else break;
            }
        }
        run_index = t2_index;
        while (true)
        {
            if (p_d1[run_index] == p_d2[run_index])
            {
                search_target = p_d1[run_index] + 1;
                run_index = search_by_fuid(p_fuid, search_target);
            }
            else
            {
                t2_decay_1 = search_by_fuid(p_fuid, p_d1[run_index]+1);
                t2_decay_2 = search_by_fuid(p_fuid, p_d2[run_index]+1);
                if ((abs(p_pid[t2_decay_1])==6)) run_index = t2_decay_1;
                else if ((abs(p_pid[t2_decay_2])==6)) run_index = t2_decay_2;
                else break;
            }
        }

        bool t1_is_sm = true;
        if ((abs(p_pid[t1_decay_1]) != 24) and abs(p_pid[t1_decay_1]) != 5) t1_is_sm = false;
        if ((abs(p_pid[t1_decay_2]) != 24) and abs(p_pid[t1_decay_2]) != 5) t1_is_sm = false;

        int *t_sm_index, *t_nonsm_index;
        int *t_sm_decay_1, *t_sm_decay_2;
        int *t_nonsm_decay_1, *t_nonsm_decay_2;

        if (t1_is_sm)
        {
            t_sm_index = &t1_index;
            t_nonsm_index = &t2_index;
            t_sm_decay_1 = &t1_decay_1;
            t_sm_decay_2 = &t1_decay_2;
            t_nonsm_decay_1 = &t2_decay_1;
            t_nonsm_decay_2 = &t2_decay_2;
        }
        else
        {
            t_sm_index = &t2_index;
            t_nonsm_index = &t1_index;
            t_sm_decay_1 = &t2_decay_1;
            t_sm_decay_2 = &t2_decay_2;
            t_nonsm_decay_1 = &t1_decay_1;
            t_nonsm_decay_2 = &t1_decay_2;
        }

        res.emplace_back(*t_sm_index);
        if (abs(p_pid[*t_sm_decay_1]) == 24)
        {
            int t_sm_decay_11, t_sm_decay_12;
            search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, *t_sm_decay_1, &t_sm_decay_11, &t_sm_decay_12);
            res.emplace_back(*t_sm_decay_2);
            res.emplace_back(t_sm_decay_11);
            res.emplace_back(t_sm_decay_12);
        }
        else
        {
            int t_sm_decay_21, t_sm_decay_22;
            search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, *t_sm_decay_2, &t_sm_decay_21, &t_sm_decay_22);
            res.emplace_back(*t_sm_decay_1);
            res.emplace_back(t_sm_decay_21);
            res.emplace_back(t_sm_decay_22);
        }
        res.emplace_back(*t_nonsm_index);
        if (abs(p_pid[*t_nonsm_decay_1]) < 5)
        {
            res.emplace_back(*t_nonsm_decay_1);
            if (abs(p_pid[*t_nonsm_decay_2]) == 22)
            {
                res.emplace_back(*t_nonsm_decay_2);
                res.emplace_back(-1);
            }
            else
            {
                int t_nonsm_decay_21, t_nonsm_decay_22;
                search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, *t_nonsm_decay_2, &t_nonsm_decay_21, &t_nonsm_decay_22);
                res.emplace_back(t_nonsm_decay_21);
                res.emplace_back(t_nonsm_decay_22);
            }
        }
        else
        {
            res.emplace_back(*t_nonsm_decay_2);
            if (abs(p_pid[*t_nonsm_decay_1]) == 22)
            {
                res.emplace_back(*t_nonsm_decay_1);
                res.emplace_back(-1);
            }
            else
            {
                int t_nonsm_decay_11, t_nonsm_decay_12;
                search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, *t_nonsm_decay_1, &t_nonsm_decay_11, &t_nonsm_decay_12);
                res.emplace_back(t_nonsm_decay_11);
                res.emplace_back(t_nonsm_decay_12);
            }
        }
        
        return res;
    }
}

RVec<int> decay_particle_index(const RVecI p_fuid, const RVecI p_pid, const RVecI p_d1, const RVecI p_d2)
{
    int run_index = 0;
    int t1_index = -1;
    int t2_index = -1;
    int not_t_index = -1;
    while (run_index < p_fuid.size())
    {
        //printf("%d %d %d\n", run_index, p_pid[run_index], p_pid[run_index+1]);
        if (abs(p_pid[run_index]) != 11)
        {
            if (abs(p_pid[run_index]) == 6) 
            {
                t1_index = run_index;
                if (abs(p_pid[run_index+1]) == 6) t2_index = run_index+1;
                else not_t_index = run_index+1;
            }
            else if (abs(p_pid[run_index+1]) == 6) 
            {
                not_t_index = run_index;
                t1_index = run_index+1;
            }
            else
            {
                run_index++;
                continue;
            }
            break;
        }
        run_index++;
    }

    if (t1_index == -1) return RVec<int>(0);
    else if ((t1_index != -1) and (t2_index == -1))
    {
        RVec<int> res;
        res.reserve(5);
        res.emplace_back(t1_index);
        run_index = t1_index;
        int search_target = -1;
        while (true)
        {
            if (p_d1[run_index] == p_d2[run_index])
            {
                search_target = p_d1[run_index] + 1;
                run_index = search_by_fuid(p_fuid, search_target);
            }
            else
            {
                int t1_decay_1 = search_by_fuid(p_fuid, p_d1[run_index]+1);
                int t1_decay_2 = search_by_fuid(p_fuid, p_d2[run_index]+1);

                search_decays_no_radiation(p_d1, p_d2, p_fuid, p_pid, run_index, &t1_decay_1, &t1_decay_2);
                
                //printf("> %d %d %d %d\n", t1_decay_1, t1_decay_2, p_pid[t1_decay_1], p_pid[t1_decay_2]);

                if (abs(p_pid[t1_decay_1]) == 24)
                {
                    int t1_decay_11, t1_decay_12;
                    search_decays(p_d1, p_d2, p_fuid, t1_decay_1, &t1_decay_11, &t1_decay_12);
                    //int t1_decay_11 = search_by_fuid(p_fuid, p_d1[t1_decay_1]+1);
                    //int t1_decay_12 = search_by_fuid(p_fuid, p_d2[t1_decay_1]+1);
                    res.emplace_back(t1_decay_2);
                    res.emplace_back(t1_decay_11);
                    res.emplace_back(t1_decay_12);
                    //printf("%d %d %d %d\n", p_pid[t1_index], p_pid[t1_decay_2], p_pid[t1_decay_11], p_pid[t1_decay_12]);
                    //if (abs(p_pid[t1_decay_2])!=5) printf("%d %d %d\n", p_pid[t1_index], p_pid[t1_decay_1], p_pid[t1_decay_2]);
                }
                else if (abs(p_pid[t1_decay_2]) == 24)
                {
                    int t1_decay_21, t1_decay_22;
                    search_decays(p_d1, p_d2, p_fuid, t1_decay_2, &t1_decay_21, &t1_decay_22);
                    //int t1_decay_21 = search_by_fuid(p_fuid, p_d1[t1_decay_2]+1);
                    //int t1_decay_22 = search_by_fuid(p_fuid, p_d2[t1_decay_2]+1);
                    res.emplace_back(t1_decay_1);
                    res.emplace_back(t1_decay_21);
                    res.emplace_back(t1_decay_22);
                    //printf("%d %d %d %d\n", p_pid[t1_index], p_pid[t1_decay_1], p_pid[t1_decay_21], p_pid[t1_decay_22]);
                }
                break;
            }
        }
        res.emplace_back(not_t_index);
        return res;
    }
    else
    {
        RVec<int> res;
        res.reserve(8);
        //res.emplace_back(t1_index);
        run_index = t1_index;
        int search_target = -1;
        int t1_decay_1, t1_decay_2, t2_decay_1, t2_decay_2;
        while (true)
        {
            if (p_d1[run_index] == p_d2[run_index])
            {
                search_target = p_d1[run_index] + 1;
                run_index = search_by_fuid(p_fuid, search_target);
            }
            else
            {
                t1_decay_1 = search_by_fuid(p_fuid, p_d1[run_index]+1);
                t1_decay_2 = search_by_fuid(p_fuid, p_d2[run_index]+1);
                //res.emplace_back(t1_decay_1);
                //res.emplace_back(t1_decay_2);
                if ((abs(p_pid[t1_decay_1])==6)) run_index = t1_decay_1;
                else if ((abs(p_pid[t1_decay_2])==6)) run_index = t1_decay_2;
                else break;
            }
        }
        //res.emplace_back(t2_index);
        run_index = t2_index;
        while (true)
        {
            if (p_d1[run_index] == p_d2[run_index])
            {
                search_target = p_d1[run_index] + 1;
                run_index = search_by_fuid(p_fuid, search_target);
            }
            else
            {
                t2_decay_1 = search_by_fuid(p_fuid, p_d1[run_index]+1);
                t2_decay_2 = search_by_fuid(p_fuid, p_d2[run_index]+1);
                //res.emplace_back(t2_decay_1);
                //res.emplace_back(t2_decay_2);
                if ((abs(p_pid[t2_decay_1])==6)) run_index = t2_decay_1;
                else if ((abs(p_pid[t2_decay_2])==6)) run_index = t2_decay_2;
                else break;
            }
        }

        bool t1_is_sm = true;
        if ((abs(p_pid[t1_decay_1]) != 24) and abs(p_pid[t1_decay_1]) != 5) t1_is_sm = false;
        if ((abs(p_pid[t1_decay_2]) != 24) and abs(p_pid[t1_decay_2]) != 5) t1_is_sm = false;

        int *t_sm_index, *t_nonsm_index;
        int *t_sm_decay_1, *t_sm_decay_2;
        int *t_nonsm_decay_1, *t_nonsm_decay_2;

        if (t1_is_sm)
        {
            t_sm_index = &t1_index;
            t_nonsm_index = &t2_index;
            t_sm_decay_1 = &t1_decay_1;
            t_sm_decay_2 = &t1_decay_2;
            t_nonsm_decay_1 = &t2_decay_1;
            t_nonsm_decay_2 = &t2_decay_2;
        }
        else
        {
            t_sm_index = &t2_index;
            t_nonsm_index = &t1_index;
            t_sm_decay_1 = &t2_decay_1;
            t_sm_decay_2 = &t2_decay_2;
            t_nonsm_decay_1 = &t1_decay_1;
            t_nonsm_decay_2 = &t1_decay_2;
        }
        //printf("%d %d %d %d %d %d\n", *t_sm_index, *t_nonsm_index, *t_sm_decay_1, *t_sm_decay_2, *t_nonsm_decay_1, *t_nonsm_decay_2);
        //printf("%d %d %d %d %d %d\n", p_pid[*t_sm_index], p_pid[*t_nonsm_index], p_pid[*t_sm_decay_1], p_pid[*t_sm_decay_2], p_pid[*t_nonsm_decay_1], p_pid[*t_nonsm_decay_2]);

        res.emplace_back(*t_sm_index);
        if (abs(p_pid[*t_sm_decay_1]) == 24)
        {
            int t_sm_decay_11, t_sm_decay_12;
            search_decays(p_d1, p_d2, p_fuid, *t_sm_decay_1, &t_sm_decay_11, &t_sm_decay_12);
            res.emplace_back(*t_sm_decay_2);
            res.emplace_back(t_sm_decay_11);
            res.emplace_back(t_sm_decay_12);
        }
        else
        {
            int t_sm_decay_21, t_sm_decay_22;
            search_decays(p_d1, p_d2, p_fuid, *t_sm_decay_2, &t_sm_decay_21, &t_sm_decay_22);
            res.emplace_back(*t_sm_decay_1);
            res.emplace_back(t_sm_decay_21);
            res.emplace_back(t_sm_decay_22);
        }
        res.emplace_back(*t_nonsm_index);
        if (abs(p_pid[*t_nonsm_decay_1]) < 5)
        {
            res.emplace_back(*t_nonsm_decay_1);
            if (abs(p_pid[*t_nonsm_decay_2]) == 22)
            {
                res.emplace_back(*t_nonsm_decay_2);
                res.emplace_back(-1);
            }
            else
            {
                int t_nonsm_decay_21, t_nonsm_decay_22;
                search_decays(p_d1, p_d2, p_fuid, *t_nonsm_decay_2, &t_nonsm_decay_21, &t_nonsm_decay_22);
                res.emplace_back(t_nonsm_decay_21);
                res.emplace_back(t_nonsm_decay_22);
            }
        }
        else
        {
            res.emplace_back(*t_nonsm_decay_2);
            if (abs(p_pid[*t_nonsm_decay_1]) == 22)
            {
                res.emplace_back(*t_nonsm_decay_1);
                res.emplace_back(-1);
            }
            else
            {
                int t_nonsm_decay_11, t_nonsm_decay_12;
                search_decays(p_d1, p_d2, p_fuid, *t_nonsm_decay_1, &t_nonsm_decay_11, &t_nonsm_decay_12);
                res.emplace_back(t_nonsm_decay_11);
                res.emplace_back(t_nonsm_decay_12);
            }
        }
        
        return res;
    }
}

RVec<int> get_pid(const RVecI p_fuid, const RVecI indices)
{
    RVec<int> res;
    res.reserve(indices.size());
    for (int i=0; i<indices.size(); i++) res.emplace_back(p_fuid[indices[i]]);
    return res;
}

float invariant_mass_top_sm(const RVecF p_e, const RVecF p_pt, const RVecF p_eta, const RVecF p_phi, const RVecI top_decay_index)
{
    if (top_decay_index.size() == 0) return -1;
    float sum_e = 0;
    float sum_px = 0;
    float sum_py = 0;
    float sum_pz = 0;
    for (int i=1; i<=3; i++)
    {
        sum_e  += p_e[top_decay_index[i]];
        sum_px += p_pt[top_decay_index[i]]*TMath::Cos(p_phi[top_decay_index[i]]);
        sum_py += p_pt[top_decay_index[i]]*TMath::Sin(p_phi[top_decay_index[i]]);
        sum_pz += p_pt[top_decay_index[i]]*TMath::SinH(p_eta[top_decay_index[i]]);
    }
    return TMath::Sqrt(sum_e*sum_e - sum_px*sum_px - sum_py*sum_py - sum_pz*sum_pz);
}

float invariant_mass_w_sm(const RVecF p_e, const RVecF p_pt, const RVecF p_eta, const RVecF p_phi, const RVecI top_decay_index)
{
    if (top_decay_index.size() == 0) return -1;
    float sum_e = 0;
    float sum_px = 0;
    float sum_py = 0;
    float sum_pz = 0;
    for (int i=2; i<=3; i++)
    {
        sum_e  += p_e[top_decay_index[i]];
        sum_px += p_pt[top_decay_index[i]]*TMath::Cos(p_phi[top_decay_index[i]]);
        sum_py += p_pt[top_decay_index[i]]*TMath::Sin(p_phi[top_decay_index[i]]);
        sum_pz += p_pt[top_decay_index[i]]*TMath::SinH(p_eta[top_decay_index[i]]);
    }
    return TMath::Sqrt(sum_e*sum_e - sum_px*sum_px - sum_py*sum_py - sum_pz*sum_pz);
}

TLorentzVector get_4vec_top_genlevel(const RVecF p_e, const RVecF p_pt, const RVecF p_eta, const RVecF p_phi, const RVecI top_decay_index, const bool wmode=false)
{
    TLorentzVector res, cache;
    if (top_decay_index.size() == 0) return res;

    res.SetPtEtaPhiM(0, 0, 0, 0);
    for (int i=(wmode ? 2 : 1); i<=3; i++)
    {
        cache.SetPtEtaPhiE(p_pt[top_decay_index[i]], p_eta[top_decay_index[i]], p_phi[top_decay_index[i]], p_e[top_decay_index[i]]);
        res += cache;
    }

    return res;

    /*
    RVecF return_thing(4);
    return_thing[0] = res.Pt();
    return_thing[1] = res.Eta();
    return_thing[2] = res.Phi();
    return_thing[3] = res.M();
    return return_thing;
    */
}

float invariant_mass_top_nonsm(const RVecF p_e, const RVecF p_pt, const RVecF p_eta, const RVecF p_phi, const RVecI top_decay_index, const bool withb=true)
{
    if (top_decay_index.size() < 8) return -1;
    float sum_e = 0;
    float sum_px = 0;
    float sum_py = 0;
    float sum_pz = 0;
    for (int i=5; i<=7; i++)
    {
        if (!withb and (i==5)) continue;
        if (top_decay_index[i] == -1) continue;
        sum_e  += p_e[top_decay_index[i]];
        sum_px += p_pt[top_decay_index[i]]*TMath::Cos(p_phi[top_decay_index[i]]);
        sum_py += p_pt[top_decay_index[i]]*TMath::Sin(p_phi[top_decay_index[i]]);
        sum_pz += p_pt[top_decay_index[i]]*TMath::SinH(p_eta[top_decay_index[i]]);
    }
    return TMath::Sqrt(sum_e*sum_e - sum_px*sum_px - sum_py*sum_py - sum_pz*sum_pz);
}

float top_sm_bl_deltaR_func(const RVecF p_eta, const RVecF p_phi, const RVecI p_pid, const RVecI decay_tops_index)
{
    if (decay_tops_index.size() < 4) return -1;
    int pid_1 = abs(p_pid[decay_tops_index[2]]);
    int pid_2 = abs(p_pid[decay_tops_index[3]]);
    if ((pid_1==11) or (pid_1==13) or (pid_1==15)) return ROOT::VecOps::DeltaR(p_eta[decay_tops_index[1]], p_eta[decay_tops_index[2]], p_phi[decay_tops_index[1]], p_phi[decay_tops_index[2]]);
    else if ((pid_2==11) or (pid_2==13) or (pid_2==15)) return ROOT::VecOps::DeltaR(p_eta[decay_tops_index[1]], p_eta[decay_tops_index[3]], p_phi[decay_tops_index[1]], p_phi[decay_tops_index[3]]);
    else return -1;
}

float top_sm_W_decay_deltaR_func(const RVecF p_eta, const RVecF p_phi, const RVecI p_pid, const RVecI decay_tops_index)
{
    if (decay_tops_index.size() < 4) return -1;
    int pid_1 = abs(p_pid[decay_tops_index[2]]);
    int pid_2 = abs(p_pid[decay_tops_index[3]]);
    return ROOT::VecOps::DeltaR(p_eta[decay_tops_index[2]], p_eta[decay_tops_index[3]], p_phi[decay_tops_index[2]], p_phi[decay_tops_index[3]]);
}

float top_sm_W_decay_deltaPhi_func(const RVecF p_eta, const RVecF p_phi, const RVecI p_pid, const RVecI decay_tops_index)
{
    if (decay_tops_index.size() < 4) return -1;
    int pid_1 = abs(p_pid[decay_tops_index[2]]);
    int pid_2 = abs(p_pid[decay_tops_index[3]]);
    return abs(ROOT::VecOps::DeltaPhi(p_phi[decay_tops_index[2]], p_phi[decay_tops_index[3]]));
}

float top_sm_l_pt(const RVecF p_pt, const RVecI p_pid, const RVecI top_decay_index, const bool nu=false)
{
    if (top_decay_index.size() < 4) return -1;
    int pid_1 = abs(p_pid[top_decay_index[2]]);
    int pid_2 = abs(p_pid[top_decay_index[3]]);
    if (nu)
    {
        if ((pid_1==12) or (pid_1==14) or (pid_1==16)) return p_pt[top_decay_index[2]];
        else if ((pid_2==12) or (pid_2==14) or (pid_2==16)) return p_pt[top_decay_index[3]];
        else return -1;
    }
    else
    {
        if ((pid_1==11) or (pid_1==13) or (pid_1==15)) return p_pt[top_decay_index[2]];
        else if ((pid_2==11) or (pid_2==13) or (pid_2==15)) return p_pt[top_decay_index[3]];
        else return -1;
    }
}

int top_sm_l_index(const RVecI p_pid, const RVecI top_decay_index, const bool nu=false)
{
    if (top_decay_index.size() < 4) return -1;
    int pid_1 = abs(p_pid[top_decay_index[2]]);
    int pid_2 = abs(p_pid[top_decay_index[3]]);
    if (nu)
    {
        if ((pid_1==12) or (pid_1==14) or (pid_1==16)) return top_decay_index[2];
        else if ((pid_2==12) or (pid_2==14) or (pid_2==16)) return top_decay_index[3];
        else return -1;
    }
    else
    {
        if ((pid_1==11) or (pid_1==13) or (pid_1==15)) return top_decay_index[2];
        else if ((pid_2==11) or (pid_2==13) or (pid_2==15)) return top_decay_index[3];
        else return -1;
    }
}

float top_nonsm_q_pt(const RVecF p_pt, const RVecI p_pid, const RVecI top_decay_index)
{
    if (top_decay_index.size() < 5) return -1;
    if (top_decay_index.size() == 5) return p_pt[top_decay_index[4]];
    return p_pt[top_decay_index[5]];
}

RVecI get_unique_id(const RVec<TRef> particle)
{
    RVecI res(particle.size());
    for (int i = 0; i < particle.size(); i++) res[i] = particle[i].GetUniqueID();
    return res;
}

bool is_daughter_of(const int mother_fuid, const int daughter_fuid, const RVecI p_fuid, const RVecI p_m1, const RVecI p_m2)
{
    //printf("mother = %d, daughter = %d\n", mother_fuid, daughter_fuid);
    if (mother_fuid == daughter_fuid) return true;
    if (mother_fuid == -1) return false;
    int tracking = search_by_fuid(p_fuid, daughter_fuid);
    while (true)
    {
        //printf("tracking = %d (%d)\n", tracking, p_fuid[tracking]);
        //printf("m1 = %d, m2 = %d\n", p_m1[tracking]+1, p_m2[tracking]+1);
        if (p_m1[tracking]+1 == mother_fuid) return true;
        else if (p_m2[tracking]+1 == mother_fuid) return true;
        else
        {
            if (p_m1[tracking] != -1) tracking = search_by_fuid(p_fuid, p_m1[tracking]+1);
            else if (p_m2[tracking] != -1) tracking = search_by_fuid(p_fuid, p_m2[tracking]+1);
            else return false;
        }
    }
}

int immediate_decay_pid(const int daughter_fuid, const RVecI p_fuid, const RVecI p_pid, const RVecI p_m1, const RVecI p_m2)
{
    int tracking = search_by_fuid(p_fuid, daughter_fuid);
    int start_pid = p_pid[tracking];
    //printf("tracking = %d, start_pid = %d\n", tracking, start_pid);
    if (tracking == -1) return 0;
    while (true)
    {
        //printf("tracking = %d, current_pid = %d\n", tracking, p_pid[tracking]);
        if (start_pid != p_pid[tracking]) return p_pid[tracking];
        if (p_m1[tracking] != -1) tracking = search_by_fuid(p_fuid, p_m1[tracking]+1);
        else if (p_m2[tracking] != -1) tracking = search_by_fuid(p_fuid, p_m2[tracking]+1);
        else return 0;
    }
}