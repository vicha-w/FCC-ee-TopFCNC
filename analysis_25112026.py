import ROOT as pyr
import argparse
import numpy as np
import os
from enum import Enum

#pyr.EnableImplicitMT(20)
ELECTRON_MASS = 0.00051099895
MUON_MASS = 0.105658

utils_header_path = os.path.join(os.getcwd(), "RDataFrame_utils.h")
#pyr.gSystem.Load("libDelphes.so")
pyr.gInterpreter.Declare('#include "{}"'.format(utils_header_path))

#include "modules/Delphes.h"
#include "classes/DelphesClasses.h"
#include "classes/DelphesFactory.h"

parser = argparse.ArgumentParser()
parser.add_argument("inputfile")
parser.add_argument("outputfile")
parser.add_argument("--jet-type", default="JetAK5", dest="jet_type")
parser.add_argument("--jet-separation", default=0.5, dest="jet_separation")
args = parser.parse_args()

#start_time = datetime.datetime.now()

tree = pyr.RDataFrame("Delphes", args.inputfile)
outfile = pyr.TFile(args.outputfile, "RECREATE")

booking_histograms = []

tree = tree.Define("GoodMuons", f"Muon.IsolationVar <= 0.12")
tree = tree.Define("GoodElectrons", f"Electron.IsolationVar <= 0.12")
tree = tree.Define("GoodPhotons", f"Photon.IsolationVar <= 0.12")
#tree = tree.Define("GoodJets", f"{args.jet_type}.PT >= 15  && !(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Photon.Eta[GoodPhotons], Photon.Phi[GoodPhotons], {args.jet_separation})) && !(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Muon.Eta[GoodMuons], Muon.Phi[GoodMuons], {args.jet_separation})) && !(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Electron.Eta[GoodElectrons], Electron.Phi[GoodElectrons], {args.jet_separation}))")
#tree = tree.Define("GoodJets", f"!(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Photon.Eta[GoodPhotons], Photon.Phi[GoodPhotons], {args.jet_separation})) && !(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Muon.Eta[GoodMuons], Muon.Phi[GoodMuons], {args.jet_separation})) && !(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Electron.Eta[GoodElectrons], Electron.Phi[GoodElectrons], {args.jet_separation}))")
#tree = tree.Define("GoodJets", f"{args.jet_type}.PT >= 10  && !(is_inrange({args.jet_type}.Eta, {args.jet_type}.Phi, Photon.Eta, Photon.Phi))")
tree = tree.Define("GoodJets", f"{args.jet_type}.PT >= 1")

for object in ["Jets", "Electrons", "Muons", "Photons"]:
    tree = tree.Define(f"Good{object}_size", f"Sum(Good{object})")

tree = tree.Define("isBJet", f"({args.jet_type}.BTag[GoodJets] & 1) == 1")
tree = tree.Define("BJet_size", f"Sum(isBJet)")
tree = tree.Define("LightJet_size", f"GoodJets_size - BJet_size")
tree = tree.Define("Lepton_size", "GoodElectrons_size + GoodMuons_size")
tree = tree.Define("Lepton_sum_charge", "Sum(Electron.Charge[GoodElectrons]) + Sum(Muon.Charge[GoodMuons])")
outfile.cd()
booking_histograms.append(tree.Histo1D((f"hist_BJet_size", f"number of b jets", 5, -0.5, 4.5), f"BJet_size"))
booking_histograms.append(tree.Histo1D((f"hist_LightJet_size", f"number of light jets", 5, -0.5, 4.5), f"LightJet_size"))
booking_histograms.append(tree.Histo2D(("hist_bjet_vs_lepton", "n_bjets vs n_leptons;number of b jets;number of leptons", 6, -0.5, 5.5, 6, -0.5, 5.5), "BJet_size", "Lepton_size"))
booking_histograms.append(tree.Histo2D(("hist_bjet_vs_light_jet", "n_bjets vs n_light_jets;number of b jets;number of light jets", 6, -0.5, 5.5, 6, -0.5, 5.5), "BJet_size", "LightJet_size"))
booking_histograms.append(tree.Histo2D(("hist_electrons_vs_goodelectrons", "number of electrons vs good electrons;electrons;good electrons", 6, -0.5, 5.5, 6, -0.5, 5.5), "Electron_size", "GoodElectrons_size"))
booking_histograms.append(tree.Histo2D(("hist_muons_vs_goodmuons", "number of muons vs good muons;muons;good muons", 6, -0.5, 5.5, 6, -0.5, 5.5), "Muon_size", "GoodMuons_size"))
booking_histograms.append(tree.Histo2D(("hist_photons_vs_goodphotons", "number of photons vs good photons;photons;good photons", 6, -0.5, 5.5, 6, -0.5, 5.5), "Photon_size", "GoodPhotons_size"))

for property in ["PT", "Eta", "Phi", "Mass"]:
    tree = tree.Define(f"Jet_{property}", f"{args.jet_type}.{property}[GoodJets]")
    tree = tree.Define(f"BJet_{property}", f"{args.jet_type}.{property}[GoodJets][isBJet]")
    #tree = tree.Define(f"Photon_{property}", f"Photon.{property}")
    tree = tree.Define(f"LightJet_{property}", f"{args.jet_type}.{property}[GoodJets][!isBJet]")
for property in ["PT", "Eta", "Phi", "Charge"]:
    tree = tree.Define(f"Electron_{property}", f"Electron.{property}[GoodElectrons]")
    tree = tree.Define(f"Muon_{property}", f"Muon.{property}[GoodMuons]")
for property in ["PT", "Eta", "Phi"]:
    tree = tree.Define(f"Photon_{property}", f"Photon.{property}[GoodPhotons]")
for property in ["PT", "Eta", "Phi", "Mass", "PID", "fUniqueID", "D1", "D2", "M1", "M2"]:
    tree = tree.Define(f"Particle_{property}", f"Particle.{property}")
tree = tree.Define("MET", "MissingET.MET[0]")
tree = tree.Define("MET_Phi", "MissingET.Phi[0]")

#tree = tree.Define("Jet_PT", "Jet.PT")
#tree = tree.Define("Jet_Eta", "Jet.Eta")
#tree = tree.Define("Jet_Phi", "Jet.Phi")
#tree = tree.Define("Jet_Flavor", "Jet.Flavor")
#tree = tree.Define("Jet_BTag", "Jet.BTag")

booking_histograms.append(tree.Histo1D((f"hist_Jet_size", f"Jet_size", 11, -0.5, 10.5), f"GoodJets_size"))
booking_histograms.append(tree.Histo1D((f"hist_Jet_PT", f"Jet_PT", 300, 0, 300), f"Jet_PT"))
booking_histograms.append(tree.Histo1D((f"hist_Jet_Eta", f"Jet_Eta", 100, -5, 5), f"Jet_Eta"))
booking_histograms.append(tree.Histo1D((f"hist_Jet_Phi", f"Jet_Phi", 200, -np.pi, np.pi), f"Jet_Phi"))

for objects in ["Electron", "Muon", "Photon"]:
    booking_histograms.append(tree.Histo1D((f"hist_{objects}_size", f"{objects}_size", 11, -0.5, 10.5), f"Good{objects}s_size"))
    booking_histograms.append(tree.Histo1D((f"hist_{objects}_PT", f"{objects}.PT", 300, 0, 300), f"{objects}_PT"))
    booking_histograms.append(tree.Histo1D((f"hist_{objects}_Eta", f"{objects}.Eta", 100, -5, 5), f"{objects}_Eta"))
    booking_histograms.append(tree.Histo1D((f"hist_{objects}_Phi", f"{objects}.Phi", 200, -np.pi, np.pi), f"{objects}_Phi"))

tree.Histo1D((f"hist_BJet_PT",  f"bjet PT", 300, 0, 300), f"BJet_PT").Write()
tree.Histo1D((f"hist_BJet_Eta", f"bjet Eta", 100, -5, 5), f"BJet_Eta").Write()
tree.Histo1D((f"hist_BJet_Phi", f"bjet Phi", 200, -np.pi, np.pi), f"BJet_Phi").Write()
tree.Histo1D((f"hist_LightJet_PT",  f"light jet PT", 300, 0, 300), f"LightJet_PT").Write()
tree.Histo1D((f"hist_LightJet_Eta", f"light jet Eta", 100, -5, 5), f"LightJet_Eta").Write()
tree.Histo1D((f"hist_LightJet_Phi", f"light jet Phi", 200, -np.pi, np.pi), f"LightJet_Phi").Write()

#for objects in ["Electron", "Muon"]:
#    for property in ["PT", "Eta", "Phi", "Charge"]:
#        tree = tree.Define(f"{objects}_{property}", f"{objects}.{property}")

booking_histograms.append(tree.Histo2D(("hist_mu_vs_e;number of muons", "n_muons vs n_electrons;number of electrons", 4, -0.5, 3.5, 4, -0.5, 3.5), "GoodMuons_size", "GoodElectrons_size"))

booking_histograms.append(tree.Histo1D(("hist_GoodPhotons_size", "number of photons with pT >= 10", 11, -0.5, 10.5), "GoodPhotons_size"))
booking_histograms.append(tree.Histo2D(("hist_Photons_vs_GoodPhotons", "number of photons vs photons with pT >= 10;all photons;photons with pT >= 10", 11, -0.5, 10.5, 11, -0.5, 10.5), "Photon_size", "GoodPhotons_size"))

tree = tree.Define("decay_tops_index", "decay_particle_index_v2(Particle.fUniqueID, Particle.PID, Particle.M1, Particle.M2, Particle.D1, Particle.D2)")
tree = tree.Define("decay_tops_pid",   "get_pid(Particle.PID, decay_tops_index)")
tree = tree.Define("top_nonsm_genlevel_mass", "invariant_mass_top_nonsm(Particle.E, Particle.PT, Particle.Eta, Particle.Phi, decay_tops_index)")
tree = tree.Define("decay_nonsm_pid_1", "decay_tops_index.size() >= 8 ? Particle.PID[decay_tops_index[6]] : 0")
tree = tree.Define("decay_nonsm_pid_2", "decay_tops_index.size() >= 8 ? Particle.PID[decay_tops_index[7]] : 0")
#tree = tree.Define("Electron_fUID", "get_unique_id(Electron.Particle)")
#tree = tree.Define("Muon_fUID", "get_unique_id(Muon.Particle)")
#tree = tree.Define("top_sm_l_fUID", "top_sm_l_pt(Particle.fUniqueID, Particle.PID, decay_tops_index)")
#tree = tree.Define("top_sm_l_index", "top_sm_l_index(Particle.PID, decay_tops_index)")

tree = tree.Define("scattering_index", "get_scattering_index(Particle.fUniqueID, Particle.PID, Particle.M1, Particle.M2)")
tree = tree.Define("scattering_deltaPhi", "scattering_index.size() == 2 ? ROOT::VecOps::DeltaPhi(Particle.Phi[scattering_index[0]], Particle.Phi[scattering_index[1]]) : -99")
tree = tree.Define("scattering_deltaR", "scattering_index.size() == 2 ? ROOT::VecOps::DeltaR(Particle.Eta[scattering_index[0]], Particle.Eta[scattering_index[1]], Particle.Phi[scattering_index[0]], Particle.Phi[scattering_index[1]]) : -1")
#tree = tree.Define("scattering_PID_1", "scattering_index.size() == 2 ? Particle.PID[scattering_index[0]]: 0")
#tree = tree.Define("scattering_PID_2", "scattering_index.size() == 2 ? Particle.PID[scattering_index[1]]: 0")
booking_histograms.append(tree.Histo1D(("hist_scattering_deltaPhi", "deltaPhi between scattered electrons", 100, -np.pi, np.pi), "scattering_deltaPhi"))
booking_histograms.append(tree.Histo1D(("hist_scattering_deltaR", "deltaR between scattered electrons", 50, 0, 5), "scattering_deltaR"))
#booking_histograms.append(tree.Histo2D(("hist_scattering_PID", "PID of scattered objects", 59, -29.5, 29.5, 59, -29.5, 29.5), "scattering_PID_1", "scattering_PID_2"))

tree = tree.Define("scattered_pid_1", "Particle.PID[4]")
tree = tree.Define("scattered_pid_2", "Particle.PID[5]")

#tree = tree.Define("top_sm_genlevel_mass", "invariant_mass_top_sm(Particle.E, Particle.PT, Particle.Eta, Particle.Phi, decay_tops_index)")
#tree = tree.Define("top_sm_genlevel_w_mass", "invariant_mass_w_sm(Particle.E, Particle.PT, Particle.Eta, Particle.Phi, decay_tops_index)")
tree = tree.Define("four_vector_top_sm_genlevel", "get_4vec_top_genlevel(Particle.E, Particle.PT, Particle.Eta, Particle.Phi, decay_tops_index)")
tree = tree.Define("four_vector_w_sm_genlevel", "get_4vec_top_genlevel(Particle.E, Particle.PT, Particle.Eta, Particle.Phi, decay_tops_index, true)")
tree = tree.Define("top_sm_genlevel_mass", "four_vector_top_sm_genlevel.M()")
tree = tree.Define("top_sm_genlevel_w_mass", "four_vector_w_sm_genlevel.M()")
tree = tree.Define("top_sm_genlevel_mass_transverse", "TMath::Sqrt(four_vector_top_sm_genlevel.E()*four_vector_top_sm_genlevel.E() - four_vector_top_sm_genlevel.Pt()*four_vector_top_sm_genlevel.Pt())")
tree = tree.Define("top_sm_genlevel_w_mass_transverse", "TMath::Sqrt(four_vector_w_sm_genlevel.E()*four_vector_w_sm_genlevel.E() - four_vector_w_sm_genlevel.Pt()*four_vector_w_sm_genlevel.Pt())")
tree = tree.Define("top_sm_genlevel_mass_transverse_fromdaughters", "decay_tops_index.size() >= 4 ? transverse_mass3(Particle.PT[decay_tops_index[1]], Particle.PT[decay_tops_index[2]], Particle.PT[decay_tops_index[3]], Particle.Phi[decay_tops_index[1]], Particle.Phi[decay_tops_index[2]], Particle.Phi[decay_tops_index[3]], Particle.Mass[decay_tops_index[1]], Particle.Mass[decay_tops_index[2]], Particle.Mass[decay_tops_index[3]]) : -1")
tree = tree.Define("top_sm_genlevel_w_mass_transverse_fromdaughters", "decay_tops_index.size() >= 4 ? transverse_mass(Particle.PT[decay_tops_index[2]], Particle.PT[decay_tops_index[3]], Particle.Phi[decay_tops_index[2]], Particle.Phi[decay_tops_index[3]], Particle.Mass[decay_tops_index[2]], Particle.Mass[decay_tops_index[3]]) : -1")
tree = tree.Define("top_sm_bl_deltaR", "top_sm_bl_deltaR_func(Particle.Eta, Particle.Phi, Particle.PID, decay_tops_index)")
tree = tree.Define("top_sm_W_decay_deltaR", "top_sm_W_decay_deltaR_func(Particle.Eta, Particle.Phi, Particle.PID, decay_tops_index)")
tree = tree.Define("top_sm_W_decay_deltaPhi", "top_sm_W_decay_deltaPhi_func(Particle.Eta, Particle.Phi, Particle.PID, decay_tops_index)")
tree = tree.Define("top_sm_b_PT", "decay_tops_index.size() >= 2 ? Particle.PT[decay_tops_index[1]] : -1")
tree = tree.Define("top_sm_l_PT", "top_sm_l_pt(Particle.PT, Particle.PID, decay_tops_index)")
booking_histograms.append(tree.Histo1D(("hist_top_sm_bl_deltaR", "deltaR between generator-level b and lepton W decay from top SM", 50, 0, 5), "top_sm_bl_deltaR"))

tree = tree.Define("top_sm_l_Eta", "top_sm_l_pt(Particle.Eta, Particle.PID, decay_tops_index)")
tree = tree.Define("top_sm_l_Phi", "top_sm_l_pt(Particle.Phi, Particle.PID, decay_tops_index)")
tree = tree.Define("top_sm_nu_PT", "top_sm_l_pt(Particle.PT, Particle.PID, decay_tops_index, true)")
tree = tree.Define("top_sm_nu_Eta", "top_sm_l_pt(Particle.Eta, Particle.PID, decay_tops_index, true)")
tree = tree.Define("top_sm_nu_Phi", "top_sm_l_pt(Particle.Phi, Particle.PID, decay_tops_index, true)")
tree = tree.Define("top_sm_nu_DeltaPhi", "abs(ROOT::VecOps::DeltaPhi(top_sm_nu_Phi, MET_Phi))")

w_lepton_decay_tree = tree.Filter("(abs(Particle.PID[decay_tops_index[2]]) > 10) && (abs(Particle.PID[decay_tops_index[3]]) > 10)")
booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_W_decay_deltaR", "deltaR between lepton W decay products from top SM", 50, 0, 5), "top_sm_W_decay_deltaR"))
booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_W_decay_deltaPhi", "deltaPhi between lepton W decay products from top SM", 60, -np.pi, np.pi), "top_sm_W_decay_deltaPhi"))
booking_histograms.append(w_lepton_decay_tree.Histo2D(("hist_top_sm_W_decay_deltaR_lepton_PT", "deltaR between lepton W decay products from top SM;DeltaR;lepton PT", 50, 0, 5, 50, 0, 100), "top_sm_W_decay_deltaR", "top_sm_l_PT"))
booking_histograms.append(w_lepton_decay_tree.Histo2D(("hist_top_sm_W_decay_deltaPhi_lepton_PT", "deltaPhi between lepton W decay products from top SM;DeltaPhi;lepton PT", 30, 0, np.pi, 50, 0, 100), "top_sm_W_decay_deltaPhi", "top_sm_l_PT"))
booking_histograms.append(w_lepton_decay_tree.Histo2D(("hist_top_sm_nu_Eta_Lepton_Eta", "Eta of gen-level nu and lepton;nu Eta;lepton Eta", 50, -5, 5, 50, -5, 5), "top_sm_nu_Eta", "top_sm_l_Eta"))
booking_histograms.append(w_lepton_decay_tree.Histo2D(("hist_top_sm_nu_PT_MET", "Phi of gen-level nu and MET;nu PT;MET", 100, 0, 100, 100, 0, 100), "top_sm_nu_PT", "MET"))
booking_histograms.append(w_lepton_decay_tree.Histo2D(("hist_top_sm_nu_Phi_MET_Phi", "Phi of gen-level nu and MET;nu Phi;MET Phi", 60, -np.pi, np.pi, 60, -np.pi, np.pi), "top_sm_nu_Phi", "MET_Phi"))
booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_nu_deltaPhi", "deltaPhi between nu and MET", 30, 0, np.pi), "top_sm_nu_DeltaPhi"))

booking_histograms.append(tree.Histo1D(("hist_top_sm_genlevel_mass", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_genlevel_w_mass", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_genlevel_massT", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass_transverse"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_genlevel_w_massT", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass_transverse"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_genlevel_massT_fromdaughters", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass_transverse_fromdaughters"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_genlevel_w_massT_fromdaughters", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass_transverse_fromdaughters"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_b_PT", "pT of b from SM top decay", 300, 0, 300), "top_sm_b_PT"))
booking_histograms.append(tree.Histo1D(("hist_top_sm_l_PT", "pT of l from SM top decay", 300, 0, 300), "top_sm_l_PT"))

#booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_genlevel_mass_w_lepton_decay", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass"))
#booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_genlevel_w_mass_w_lepton_decay", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass"))
#booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_genlevel_massT_w_lepton_decay", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass_transverse"))
#booking_histograms.append(w_lepton_decay_tree.Histo1D(("hist_top_sm_genlevel_w_massT_w_lepton_decay", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass_transverse"))

w_lepton_decay_nuscatter_tree = w_lepton_decay_tree.Filter("abs(Particle.PID[4]) == 12")
w_lepton_decay_elscatter_tree = w_lepton_decay_tree.Filter("abs(Particle.PID[4]) == 11")

booking_histograms.append(w_lepton_decay_nuscatter_tree.Histo1D(("hist_top_sm_genlevel_mass_w_lepton_decay_nuscatter", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass"))
booking_histograms.append(w_lepton_decay_nuscatter_tree.Histo1D(("hist_top_sm_genlevel_w_mass_w_lepton_decay_nuscatter", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass"))
booking_histograms.append(w_lepton_decay_nuscatter_tree.Histo1D(("hist_top_sm_genlevel_massT_w_lepton_decay_nuscatter", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass_transverse"))
booking_histograms.append(w_lepton_decay_nuscatter_tree.Histo1D(("hist_top_sm_genlevel_w_massT_w_lepton_decay_nuscatter", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass_transverse"))
booking_histograms.append(w_lepton_decay_nuscatter_tree.Histo2D(("hist_top_sm_nu_PT_MET_nuscatter", "Phi of gen-level nu and MET;nu PT;MET", 100, 0, 100, 100, 0, 100), "top_sm_nu_PT", "MET"))
booking_histograms.append(w_lepton_decay_nuscatter_tree.Histo2D(("hist_top_sm_nu_Phi_MET_Phi_nuscatter", "Phi of gen-level nu and MET;nu Phi;MET Phi", 60, -np.pi, np.pi, 60, -np.pi, np.pi), "top_sm_nu_Phi", "MET_Phi"))
booking_histograms.append(w_lepton_decay_elscatter_tree.Histo1D(("hist_top_sm_genlevel_mass_w_lepton_decay_elscatter", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass"))
booking_histograms.append(w_lepton_decay_elscatter_tree.Histo1D(("hist_top_sm_genlevel_w_mass_w_lepton_decay_elscatter", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass"))
booking_histograms.append(w_lepton_decay_elscatter_tree.Histo1D(("hist_top_sm_genlevel_massT_w_lepton_decay_elscatter", "reconstructed SM top mass", 300, 0, 300), "top_sm_genlevel_mass_transverse"))
booking_histograms.append(w_lepton_decay_elscatter_tree.Histo1D(("hist_top_sm_genlevel_w_massT_w_lepton_decay_elscatter", "reconstructed SM W mass", 300, 0, 300), "top_sm_genlevel_w_mass_transverse"))
booking_histograms.append(w_lepton_decay_elscatter_tree.Histo2D(("hist_top_sm_nu_PT_MET_elscatter", "Phi of gen-level nu and MET;nu PT;MET", 100, 0, 100, 100, 0, 100), "top_sm_nu_PT", "MET"))
booking_histograms.append(w_lepton_decay_elscatter_tree.Histo2D(("hist_top_sm_nu_Phi_MET_Phi_elscatter", "Phi of gen-level nu and MET;nu Phi;MET Phi", 60, -np.pi, np.pi, 60, -np.pi, np.pi), "top_sm_nu_Phi", "MET_Phi"))

tree = tree.Define("fcnc_top_pt", "Particle.PT[6]")
tree = tree.Define("fcnc_top_eta", "Particle.Eta[6]")
tree = tree.Define("fcnc_top_phi", "Particle.Phi[6]")
tree = tree.Define("fcnc_lightquark_pt", "Particle.PT[7]")
tree = tree.Define("fcnc_lightquark_eta", "Particle.Eta[7]")
tree = tree.Define("fcnc_lightquark_phi", "Particle.Phi[7]")
booking_histograms.append(tree.Histo2D(("hist_fcnc_top_vs_lightquark_pt", "pT between top vs light quark from FCNC vertex;top pT;light quark pT", 300, 0, 300, 300, 0, 300), "fcnc_top_pt", "fcnc_lightquark_pt"))
booking_histograms.append(tree.Histo2D(("hist_fcnc_top_vs_lightquark_eta", "eta between top vs light quark from FCNC vertex;top eta;light quark eta", 100, -5, 5, 100, -5, 5), "fcnc_top_eta", "fcnc_lightquark_eta"))
booking_histograms.append(tree.Histo2D(("hist_fcnc_top_vs_lightquark_phi", "phi between top vs light quark from FCNC vertex;top phi;light quark phi", 100, -np.pi, np.pi, 100, -np.pi, np.pi), "fcnc_top_phi", "fcnc_lightquark_phi"))

### EVENT CATEGORIES
# main targets: t -> H q, H -> b b, t -> W b, W -> (l v OR q q)
# final states:
# - bbq+blv
# - bbq+bqq

bp_trees = {}
b_trees = {}

for bjet_num in [1, 2, 3]:
    bp_trees[bjet_num] = tree.Filter(f"BJet_size >= {bjet_num}", f"At least {bjet_num} b jets")
    b_trees[bjet_num]  = tree.Filter(f"BJet_size == {bjet_num}", f"Exactly {bjet_num} b jets")

bp_qp_trees = {}
bp_q_trees = {}
b_qp_trees = {}
b_q_trees = {}

for bjet_num in [1, 2, 3]:
    bp_qp_trees[bjet_num] = {}
    bp_q_trees[bjet_num] = {}
    b_qp_trees[bjet_num] = {}
    b_q_trees[bjet_num] = {}
    for lightjet_num in [1, 2, 3]:
        bp_qp_trees[bjet_num][lightjet_num] = bp_trees[bjet_num].Filter(f"LightJet_size >= {lightjet_num}", f"At least {lightjet_num} light jets")
        bp_q_trees[bjet_num][lightjet_num]  = bp_trees[bjet_num].Filter(f"LightJet_size == {lightjet_num}", f"Exactly {lightjet_num} light jets")
        b_qp_trees[bjet_num][lightjet_num]  = b_trees[bjet_num].Filter(f"LightJet_size >= {lightjet_num}", f"At least {lightjet_num} light jets")
        b_q_trees[bjet_num][lightjet_num]   = b_trees[bjet_num].Filter(f"LightJet_size == {lightjet_num}", f"Exactly {lightjet_num} light jets")

bp_qp_nolep_trees = {}
bp_q_nolep_trees = {}
b_qp_nolep_trees = {}
b_q_nolep_trees = {}
#bp_qp_withlep_trees = {}
#bp_q_withlep_trees = {}
#b_qp_withlep_trees = {}
#b_q_withlep_trees = {}

for bjet_num in [1, 2, 3]:
    bp_qp_nolep_trees[bjet_num] = {}
    bp_q_nolep_trees[bjet_num] = {}
    b_qp_nolep_trees[bjet_num] = {}
    b_q_nolep_trees[bjet_num] = {}
    #bp_qp_withlep_trees[bjet_num] = {}
    #bp_q_withlep_trees[bjet_num] = {}
    #b_qp_withlep_trees[bjet_num] = {}
    #b_q_withlep_trees[bjet_num] = {}
    for lightjet_num in [1, 2, 3]:
        bp_qp_nolep_trees[bjet_num][lightjet_num] = bp_qp_trees[bjet_num][lightjet_num].Filter("Lepton_size == 0", "No leptons")
        bp_q_nolep_trees[bjet_num][lightjet_num] = bp_q_trees[bjet_num][lightjet_num].Filter("Lepton_size == 0", "No leptons")
        b_qp_nolep_trees[bjet_num][lightjet_num] = b_qp_trees[bjet_num][lightjet_num].Filter("Lepton_size == 0", "No leptons")
        b_q_nolep_trees[bjet_num][lightjet_num] = b_q_trees[bjet_num][lightjet_num].Filter("Lepton_size == 0", "No leptons")
        #bp_qp_withlep_trees[bjet_num][lightjet_num] = bp_qp_trees[bjet_num][lightjet_num].Filter("Lepton_size >= 1", "At least one lepton")
        #bp_q_withlep_trees[bjet_num][lightjet_num] = bp_q_trees[bjet_num][lightjet_num].Filter("Lepton_size >= 1", "At least one lepton")
        #b_qp_withlep_trees[bjet_num][lightjet_num] = b_qp_trees[bjet_num][lightjet_num].Filter("Lepton_size >= 1", "At least one lepton")
        #b_q_withlep_trees[bjet_num][lightjet_num] = b_q_trees[bjet_num][lightjet_num].Filter("Lepton_size >= 1", "At least one lepton")

table_pointers = []
table_names = []
for b in [1, 2, 3]:
    for q in [1, 2, 3]:
        #for tree_coll in [bp_qp_nolep_trees, bp_q_nolep_trees, b_qp_nolep_trees, b_q_nolep_trees, bp_qp_withlep_trees, bp_q_withlep_trees, b_qp_withlep_trees, b_q_withlep_trees]:
        for tree_coll in [bp_qp_nolep_trees, bp_q_nolep_trees, b_qp_nolep_trees, b_q_nolep_trees]:
            table_pointers.append(tree_coll[b][q])
        for tree_name in ["b{}p_q{}p_nolep_trees", "b{}p_q{}_nolep_trees", "b{}_q{}p_nolep_trees", "b{}_q{}_nolep_trees", "b{}p_q{}p_withlep_trees", "b{}p_q{}_withlep_trees", "b{}_q{}p_withlep_trees", "b{}_q{}_withlep_trees"]:
            table_names.append(tree_name.format(b, q))

cut_flow_count = []
cut_flow_headers = []

for rdf, name in zip(table_pointers, table_names):
    print(name)
    rdf.Report().Print()
    rdr_report = rdf.Report().GetValue()

    index = 0
    rcfr_index = rdr_report.begin()[index]
    cut_flow_count.append(rcfr_index.GetAll())
    while rcfr_index != rdr_report.end()[0]:
        cut_flow_count.append(rcfr_index.GetPass())
        index += 1
        rcfr_index = rdr_report.begin()[index]
    cut_flow_headers += [f"{name}_{count}" for count in range(index+1)]

print(','.join(cut_flow_headers))
print(','.join([str(n) for n in cut_flow_count]))

for hist in booking_histograms: 
    #print(hist.GetName())
    hist.Write()
outfile.Close()


snapshot_columns = [
    #"top_sm_l_fUID", 
    "Electron_size", "Muon_size",
    #"Electron_PT", "Electron_Eta", "Electron_Phi", "Electron_Charge", "Electron_fUID",
    #"Muon_PT", "Muon_Eta", "Muon_Phi", "Muon_Charge", "Muon_fUID",
    "BJet_PT", "BJet_Eta", "BJet_Phi", "BJet_Mass",
    "LightJet_PT", "LightJet_Eta", "LightJet_Phi", "LightJet_Mass",
    "decay_tops_index", "decay_tops_pid", "top_sm_b_PT", "scattered_pid_1", "scattered_pid_2",
    "top_sm_bl_deltaR",
    "Particle_PID", "Particle_PT", "Particle_Eta", "Particle_Phi", "Particle_Mass", "Particle_fUniqueID", 
    #"Particle_D1", "Particle_D2", "Particle_M1", "Particle_M2",
    "MET", "MET_Phi",
    "top_sm_genlevel_mass", "top_sm_genlevel_w_mass",
    "top_sm_genlevel_mass_transverse", "top_sm_genlevel_w_mass_transverse",
    "top_sm_genlevel_mass_transverse_fromdaughters", "top_sm_genlevel_w_mass_transverse_fromdaughters",
    "top_sm_l_PT", "top_sm_l_Eta", "top_sm_l_Phi", "top_sm_nu_PT", "top_sm_nu_Eta", "top_sm_nu_Phi", "top_sm_nu_DeltaPhi",
]
snapshot_columns_l = [
    "Lepton_PT", "Lepton_Eta", "Lepton_Phi", "bl_Mass", "lv_Mass", "blv_Mass", "lv_MassT", "blv_MassT", "lv_MassT_cheatcode", "blv_MassT_cheatcode"
]
snapshot_columns_3q = ["LightJet1_PT", "LightJet1_Eta", "LightJet1_Phi", "LightJet1_Mass", "LightJet2_PT", "LightJet2_Eta", "LightJet2_Phi", "LightJet2_Mass", "qq_Mass", "qqb_Mass"]

rdf_snapshot_opts = pyr.RDF.RSnapshotOptions()
rdf_snapshot_opts.fMode = "UPDATE"
#bbq_blv_tree.Snapshot("snapshots/bbq_blv", args.outputfile, snapshot_columns, rdf_snapshot_opts)
#bbq_bqq_tree.Snapshot("snapshots/bbq_bqq", args.outputfile, snapshot_columns, rdf_snapshot_opts)
#tree.Snapshot("snapshots/all", args.outputfile, ["decay_tops_index", "Particle_PID", "Particle_PT", "Particle_Eta", "Particle_Phi", 
#    "Electron_PT", "Electron_Eta", "Electron_Phi", 
#    "Muon_PT", "Muon_Eta", "Muon_Phi", 
#    "BJet_PT", "BJet_Eta", "BJet_Phi", "BJet_Mass",
#    "LightJet_PT", "LightJet_Eta", "LightJet_Phi", "LightJet_Mass",], rdf_snapshot_opts)