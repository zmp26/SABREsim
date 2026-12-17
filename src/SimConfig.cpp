#include "SimConfig.h"
#include "ConsoleColorizer.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include "TString.h"

SimConfig::SimConfig(const std::string& filename)
	: filename_(filename),
	  detmc_version_(0),
	  beam_parX_(0.), beam_parY_(0.),
	  beam_offsetX_(0.), beam_offsetY_(0.),
	  beam_energy_(0.), recoil_excitation_energy_(0.),
	  SPS_coinc(true),
	  SPS_ThetaMin(0.), SPS_ThetaMax(0.),
	  SPS_PhiMin(0.), SPS_PhiMax(0.),
	  SPS_SigmaE(0.), SPS_SigmaTheta(0.), SPS_SigmaPhi(0.),
	  SPS_ApertureDist(0.),
	  SABRE_DefaultResolutionMeV(0.), SABRE_DefaultThresholdMeV(0.)
{

	targetLoss_par_.resize(4, "none");
	deadLayerLoss_par_.resize(4, "none");
	enableStraggle_par_.resize(4,false);
	targetStraggle_par_.resize(4,"none");

	masstable = new MassTable;
	masstable->Init("/home/zachpurcell/SABREsim/config/masstable.dat");
}

SimConfig::~SimConfig(){
	if(masstable) delete masstable;
	masstable = nullptr;
}

std::string SimConfig::Trim(const std::string& s){
	auto start = s.find_first_not_of(" \t\r\n");
	auto end = s.find_last_not_of(" \t\r\n");
	if(start == std::string::npos) return "";
	return s.substr(start, end-start+1);
}

bool SimConfig::Parse(){
	std::ifstream infile(filename_);
	if(!infile.is_open()){
		ConsoleColorizer::PrintRed(Form("Error! Could not open config file: %s",filename_.data()));
		return false;
	}

	std::string line, section;
	while(std::getline(infile, line)){
		line = Trim(line);
		if(line.empty() || line[0] == '#') continue;

		if(line.front() == '[' && line.back() == ']'){
			section = line.substr(1, line.size() -2);
			continue;
		}

		auto eq = line.find('=');
		if(eq == std::string::npos) continue;
		std::string key = Trim(line.substr(0,eq));
		std::string val = Trim(line.substr(eq+1));

		if(section == "General"){
			if(key == "detmc_version") detmc_version_ = std::stoi(val);
			else if(key == "infile") infile_ = val;
			else if(key == "detfile") detfile_ = val;
			else if(key == "treefile") treefile_ = val;
			else if(key == "histofile") histofile_ = val;
		}
		else if(section == "Kinematics"){
			if(key == "beam"){
				std::stringstream ss(val);
				if(ss >> beam_.A >> beam_.sym){
					//use mass table to set mass here
					beam_.massMeV = masstable->GetNuclearMassMeV(beam_.sym.data(), beam_.A);
					std::cout << "beam mass = " << masstable->GetNuclearMassMeV(beam_.sym.data(), beam_.A) << std::endl;
				} else {
					std:: cout << "issues reading beam, check formatting" << std::endl; 
				}
			}
			else if(key == "target"){
				std::stringstream ss(val);
				if(ss >> target_.A >> target_.sym){
					//use mass table to set mass here
					target_.massMeV = masstable->GetNuclearMassMeV(target_.sym.data(), target_.A);
					std::cout << "target mass = " << masstable->GetNuclearMassMeV(target_.sym.data(), target_.A) << std::endl;
				} else {
					std:: cout << "issues reading target, check formatting" << std::endl; 
				}
			}
			else if(key == "recoil"){
				std::stringstream ss(val);
				if(ss >> recoil_.A >> recoil_.sym){
					//use mass table to set mass here
					recoil_.massMeV = masstable->GetNuclearMassMeV(recoil_.sym.data(), recoil_.A);
					std::cout << "recoil mass = " << masstable->GetNuclearMassMeV(recoil_.sym.data(), recoil_.A) << std::endl;
				} else {
					std:: cout << "issues reading recoil, check formatting" << std::endl; 
				}
			}
			else if(key == "ejectile"){
				std::stringstream ss(val);
				if(ss >> ejectile_.A >> ejectile_.sym){
					//use mass table to set mass here
					ejectile_.massMeV = masstable->GetNuclearMassMeV(ejectile_.sym.data(), ejectile_.A);
					std::cout << "ejectile mass = " << masstable->GetNuclearMassMeV(ejectile_.sym.data(), ejectile_.A) << std::endl;
				} else {
					std:: cout << "issues reading ejectile, check formatting" << std::endl; 
				}
			}
			else if(key == "beam_energy") beam_energy_ = std::stod(val);
			else if(key == "recoil_excitation_energy") recoil_excitation_energy_ = std::stod(val);
		}
		else if(section == "TargetLosses"){
			if(key.rfind("targetLoss_par",0) == 0){
				int idx = key.back() - '0';
				if(idx >= 1 && idx <= 4) targetLoss_par_[idx-1] = val;
			}
		}
		else if(section == "TargetAngularStraggling"){

			if(key == "straggleseed"){
				if(val.empty() || val.front() == '-'){
					ConsoleColorizer::PrintRed(Form("Error! Invalid StraggleSeed value: %s", val.c_str()));
				} else {
					try {
						size_t parsed_chars = 0;
						unsigned long long seed_val = std::stoull(val, &parsed_chars, 10);
						std::string trailing = Trim(val.substr(parsed_chars));
						if(!trailing.empty()){
							ConsoleColorizer::PrintRed(Form("Error! Unexpected trailing characters in straggleseed: %s", val.c_str()));
						} else {
							straggleseed = seed_val;
						}
					} catch(const std::exception&){
						ConsoleColorizer::PrintRed(Form("Error! Could not parse straggleseed: %s", val.c_str()));
					}
				}
			} 

			else if(key.rfind("enableStraggle", 0) == 0){
				int idx = key.back() - '0';
				if(idx >= 1 && idx <= 4){
					bool tmp = false;
					std::istringstream(val) >> std::boolalpha >> tmp;
					enableStraggle_par_[idx-1] = tmp;
				}


			} else if(key.rfind("straggle",0) == 0){

				int idx = key.back() - '0';
				if(idx >= 1 && idx <= 4) targetStraggle_par_[idx-1] = val;

			}
		}
		else if(section == "DeadLayerLosses"){
			if(key.rfind("deadLayerLoss_par",0) == 0){
				int idx = key.back() - '0';
				if(idx >= 1 && idx <= 4) deadLayerLoss_par_[idx-1] = val;
			}
		}
		else if(section == "Beamspot"){
			if(key == "beamseed"){
				if(val.empty() || val.front() == '-'){
					ConsoleColorizer::PrintRed(Form("Error! Invalid beamseed value: %s", val.c_str()));
				} else {
					try {
						size_t parsed_chars = 0;
						unsigned long long seed_val = std::stoull(val, &parsed_chars, 10);
						std::string trailing = Trim(val.substr(parsed_chars));
						if(!trailing.empty()){
							ConsoleColorizer::PrintRed(Form("Error! Unexpected trailing characters in beamseed: %s", val.c_str()));
						} else {
							beamseed = seed_val;
						}
					} catch(const std::exception&){
						ConsoleColorizer::PrintRed(Form("Error! Could not parse beamseed: %s", val.c_str()));
					}
				}
			}
			else if(key == "profile") beam_profile_ = val;
			else if(key == "parX") beam_parX_ = std::stod(val);
			else if(key == "parY") beam_parY_ = std::stod(val);
			else if(key == "beam_offsetX") beam_offsetX_ = std::stod(val);
			else if(key == "beam_offsetY") beam_offsetY_ = std::stod(val);
		}
		else if(section == "SPS"){
			if(key == "spsseed"){
				if(val.empty() || val.front() == '-'){
					ConsoleColorizer::PrintRed(Form("Error! Invalid spsseed value: %s", val.c_str()));
				} else {
					try {
						size_t parsed_chars = 0;
						unsigned long long seed_val = std::stoull(val, &parsed_chars, 10);
						std::string trailing = Trim(val.substr(parsed_chars));
						if(!trailing.empty()){
							ConsoleColorizer::PrintRed(Form("Error! Unexpected trailing characters in spsseed: %s", val.c_str()));
						} else {
							spsseed = seed_val;
						}
					} catch(const std::exception&){
						ConsoleColorizer::PrintRed(Form("Error! Could not parse spsseed: %s", val.c_str()));
					}
				}
			}
			else if(key == "Coincidence") std::istringstream(val) >> std::boolalpha >> SPS_coinc;
			else if(key == "ThetaMin") SPS_ThetaMin = std::stod(val);
			else if(key == "ThetaMax") SPS_ThetaMax = std::stod(val);
			else if(key == "PhiMin") SPS_PhiMin = std::stod(val);
			else if(key == "PhiMax") SPS_PhiMax = std::stod(val);
			else if(key == "SigmaE") SPS_SigmaE = std::stod(val);
			else if(key == "SigmaTheta") SPS_SigmaTheta = std::stod(val);
			else if(key == "SigmaPhi") SPS_SigmaPhi = std::stod(val);
			else if(key == "ApertureDist") SPS_ApertureDist = std::stod(val);
		}
		else if(section == "SABRE"){
			if(key == "resolutionseed"){
				if(val.empty() || val.front() == '-'){
					ConsoleColorizer::PrintRed(Form("Error! Invalid resolutionseed value: %s", val.c_str()));
				} else {
					try {
						size_t parsed_chars = 0;
						unsigned long long seed_val = std::stoull(val, &parsed_chars, 10);
						std::string trailing = Trim(val.substr(parsed_chars));
						if(!trailing.empty()){
							ConsoleColorizer::PrintRed(Form("Error! Unexpected trailing characters in resolutionseed: %s", val.c_str()));
						} else {
							resolutionseed = seed_val;
						}
					} catch(const std::exception&){
						ConsoleColorizer::PrintRed(Form("Error! Could not parse resolutionseed: %s", val.c_str()));
					}
				}
			}
			else if(key == "DefaultResolutionMeV") SABRE_DefaultResolutionMeV = std::stod(val);
			else if(key == "DefaultThresholdMeV") SABRE_DefaultThresholdMeV = std::stod(val);
		}
	}

	reaction_ = target_.ToString() + "(" + beam_.ToString() + "," + ejectile_.ToString() + ")" + recoil_.ToString();

	// std::cout << "beam\t A = " << beam_.A << "\tsym = " << beam_.sym << "\tmass = " << beam_.massMeV << std::endl;
	// std::cout << "target\t A = " << target_.A << "\tsym = " << target_.sym << "\tmass = " << target_.massMeV << std::endl;
	// std::cout << "ejectile\t A = " << ejectile_.A << "\tsym = " << ejectile_.sym << "\tmass = " << ejectile_.massMeV << std::endl;
	// std::cout << "recoil\t A = " << recoil_.A << "\tsym = " << recoil_.sym << "\tmass = " << recoil_.massMeV << std::endl; 

	infile.close();
	return true;

}
