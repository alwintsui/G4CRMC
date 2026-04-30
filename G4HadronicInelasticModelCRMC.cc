#include "G4HadronicInelasticModelCRMC.hh"
#include "G4SystemOfUnits.hh"
#include "G4ParticleTable.hh"
#include "G4IonTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4ThreeVector.hh"
#include "G4NucleiProperties.hh"

#include "Randomize.hh"

#include <cstdlib>
#include <iostream>
#include <string>
#include <math.h>

#define MAX_ENERGY_LAB_GEV 100000000.
#define MAX_ENERGY_CMS_GEV 30000.      // assuming that the target is <=100 times heavier than the projectile

#define IGNORE_PARTICLE_UNKNOWN_PDGID    false
#define USE_ENERGY_CORR                  false
#define ENERGY_NON_CONSERVATION_RESAMPLE false
#define ENERGY_NON_CONSERVATION_EMAX_GEV 0.999
#define ENERGY_NON_CONSERVATION_FRACTION_MAX 0.00001
#define ENERGY_NON_CONSERVATION_FRACTION_MAX_ATTEMPT 10
#define ENERGY_NON_CONSERVATION_FRACTION_MAX_ENERGYTRY ENERGY_NON_CONSERVATION_EMAX_GEV

#define SPLIT_MULTI_NEUTRONS_MAXN 10 
#define PARTICLE_MULTI_NEUTRONS_ERRORCODE -1 

#define ERROR_REPORT_EMAIL "andrii.tykhonov@SPAMNOTcern.ch"
#define CRMC_CONFIG_FILE_ENV_VARIABLE "CRMC_CONFIG_FILE"

//***********************************
// CRMC ION DEFINITION
// ID = CRMC_ION_COEF_0 + 
//      CRMC_ION_COEF_Z * Z + 
//      CRMC_ION_COEF_A * A
//
#define CRMC_ION_COEF_0  1000000000
#define CRMC_ION_COEF_Z  10000
#define CRMC_ION_COEF_A  10
//***********************************

G4HadronicInelasticModelCRMC::G4HadronicInelasticModelCRMC(int model, const G4String& modelName):
  G4HadronicInteraction(modelName), fPrintDebug(false)
{
	SetMaxEnergy(MAX_ENERGY_LAB_GEV * GeV);



	//int model = 1; // Epos (use temporary), it is faster
	//int model = 12; // Dpmjet
	//int seed  = 1;  // 
	fmodel = model;
	int seed  = CLHEP::HepRandom::getTheSeed();
	int produce_tables     = 0;                         // CRMC default, see CRMCoptions.cc in the CRMC package
	fTypeOutput            = 0;                         // CRMC default, see CRMCoptions.cc in the CRMC package
	std::string crmc_param = GetCrmcParamPath();        //"crmc.param"; // CRMC default, see CRMCoptions.cc in the CRMC package
	
	fInterface = new CRMCinterface();
	fInterface->init(model);

	// Patch from Nicola Mori
	// Convert C strings to Fortran strings
 	// FIXME: this buffer is not deleted and thus generates a memory leak; however it is not clear how long the Fortran code
	//        will make use of the string, so for now let's live with this small leak.
	char *crmc_param_fstr = new char[1000]; // The buffer size is matched with the string size in Fortran code (see crmc_init_f subroutine)
	char *output_fstr = new char[1000]; // Empty string
	try {
		ConvertToFortran(crmc_param.c_str(), 1000, crmc_param_fstr);
		ConvertToFortran("", 1000, output_fstr);
	} catch(std::runtime_error &err) {
		delete[] crmc_param_fstr;
		throw &err;
	}

	// open FORTRAN IO at first call
	fInterface->crmc_init(MAX_ENERGY_CMS_GEV,seed,model,produce_tables,fTypeOutput,crmc_param_fstr,output_fstr,0);

	// final state
	finalState = new G4HadFinalState();

	// geant4 particle helpers (tables)
	fParticleTable = G4ParticleTable::GetParticleTable();
	fIonTable      = fParticleTable->GetIonTable();

}

std::string G4HadronicInelasticModelCRMC::GetCrmcParamPath(){
	const char*  crmcParamPath = getenv (CRMC_CONFIG_FILE_ENV_VARIABLE);
	if (crmcParamPath==nullptr){
		std::ostringstream errorstr;
		errorstr<<"CRMC ERROR: could not find crmc param file, please check "<< CRMC_CONFIG_FILE_ENV_VARIABLE <<" envornoment variable!";
		throw std::runtime_error(errorstr.str());
	}
	G4cout<< "Using CRMC parameter file: " << crmcParamPath << G4endl;
	return crmcParamPath;
}

// This function is added as a part of a Patch from Nicola Mori
void G4HadronicInelasticModelCRMC::ConvertToFortran(const char* cstring, std::size_t fstring_len, char* fstring){
	std::size_t inlen = std::strlen(cstring);
	std::size_t cpylen = std::min(inlen, fstring_len);
	if (inlen > fstring_len){
		throw std::runtime_error("[G4HadronicInelasticModelCRMC::ConvertToFortran]: Fortran string buffer size (" + 
		std::to_string(fstring_len) + " is smaller that C string (size: " + std::to_string(inlen));
	}
	std::copy(cstring, cstring + cpylen, fstring);
	std::fill(fstring + cpylen, fstring + fstring_len, ' ');
}

G4HadronicInelasticModelCRMC::~G4HadronicInelasticModelCRMC()
{}

G4HadFinalState * G4HadronicInelasticModelCRMC::ApplyYourself(const G4HadProjectile &aTrack, G4Nucleus &targetNucleus){

	//* leanup data vectors
	gCRMC_data.Clean();

	//* cleanup geant4 final state vector
	finalState->Clear();
	finalState->SetStatusChange(G4HadFinalStateStatus::stopAndKill); // TODO: check: inelastic collisions kills previos particles?

	//* git input particles parameters
	int id_proj  = aTrack.GetDefinition()->GetPDGEncoding();
	int id_targ  = targetNucleus.GetZ_asInt()*10000 +  targetNucleus.GetA_asInt()*10;
	double p_proj = aTrack.Get4Momentum().pz() / GeV; 
	double e_proj = aTrack.Get4Momentum().e()  / GeV; 
	double p_targ = 0.; 
	double e_targ = G4NucleiProperties::GetNuclearMass(targetNucleus.GetA_asInt(),targetNucleus.GetZ_asInt()) / GeV;
	double e_initial = e_proj + e_targ;
	// ... bug fix (March 2, 2020 - momentum per nucleon!)
	double a_proj = (double)(aTrack.GetDefinition()->GetAtomicMass()); // GetAtomicNumber());
	if(a_proj<1.0) a_proj = 1.0; // explanation: if particle is not an ion/proton, the GetAtomicMass returns 0
	double a_targ = (double)(targetNucleus.GetA_asInt());
	


	//* DEBUG messages
	if(fPrintDebug){
		G4cout<<"\n\n\n\n\n\n\n=============================================="<<G4endl;
		G4cout<<"Start interaction"<<G4endl;
		G4cout<<"id_proj="<<id_proj<<G4endl;
		G4cout<<"id_targ="<<id_targ<<G4endl;
		G4cout<<"p_proj="<<p_proj<<G4endl;
		G4cout<<"p_targ="<<p_targ<<G4endl;
	}
	
	
	
	//=================================================
	// sample 1 interaction until the energy 
	// conservation is fulfilled
	int resample_attampts = 1;
	double max_energy_diff = ENERGY_NON_CONSERVATION_EMAX_GEV;
	double energy_diff_coef =1.;
	double forbid_energy_corr = false;
	while(true){

		// set up input particle type and energy
		int n_events = fmodel>1 ? 1 : 2;   // initiate with 1 event for every model except for 
		                                   // EPOS (fmodel=0 or 1)  n_events=2 in this case - don't know why but it works (avoids segfault)
		fInterface->crmc_set(
			n_events,           //fNCollision,
			p_proj / a_proj,    //fCfg.fProjectileMomentum (per nucleon!!!),
			p_targ / a_targ,    //fCfg.fTargetMomentum (per nucleon!!!),
			id_proj,            //fCfg.fProjectileId,
			id_targ);           //fCfg.fTargetId);
			// run one interaction

		// generate one event
		fInterface->crmc_generate(
			fTypeOutput, // fCfg.fTypoaut,
			1,           // iColl+1,
			gCRMC_data.fNParticles,
			gCRMC_data.fImpactParameter,
			gCRMC_data.fPartId[0],
			gCRMC_data.fPartPx[0],
			gCRMC_data.fPartPy[0],
			gCRMC_data.fPartPz[0],
			gCRMC_data.fPartEnergy[0],
			gCRMC_data.fPartMass[0],
			gCRMC_data.fPartStatus[0]);

		// split Z=0 A>1 "particles" into multiple neutrons
		SplitMultiNeutrons(gCRMC_data);

		// energy check
		double e_final =0;
		for(int i=0; i<gCRMC_data.fNParticles;i++){
			if (gCRMC_data.fPartStatus[i]!=1) continue; // only final state particles
			G4ParticleDefinition* pdef;
			int Z_test = (gCRMC_data.fPartId[i] - CRMC_ION_COEF_0)/CRMC_ION_COEF_Z;
			int A_test = (gCRMC_data.fPartId[i] - CRMC_ION_COEF_0 - CRMC_ION_COEF_Z*Z_test)/CRMC_ION_COEF_A;
			if(fPrintDebug){
				G4cout<<G4endl;
				G4cout<<"**********************************************************************"<<G4endl;
				G4cout<<"PDG test: " << gCRMC_data.fPartId[i] << G4endl;
				G4cout<<"fIonTable->GetIon(Z_test, A_test)                  = " << fIonTable->GetIon(Z_test, A_test)  << G4endl;
				G4cout<<"ParticleTable->FindParticle(gCRMC_data.fPartId[i]) = " << fParticleTable->FindParticle(gCRMC_data.fPartId[i])  << G4endl;
				G4cout<<"**********************************************************************"<<G4endl;
			}

			//pdef = fParticleTable->FindParticle(gCRMC_data.fPartId[i]);
			int pdef_errorcode;
			pdef = GetParticleDefinition(gCRMC_data.fPartId[i],pdef_errorcode);
			if(!pdef && IGNORE_PARTICLE_UNKNOWN_PDGID){
				continue;
			}

			double p2 = std::pow(gCRMC_data.fPartPx[i],2) + std::pow(gCRMC_data.fPartPy[i],2) +  std::pow(gCRMC_data.fPartPz[i],2);
			double m  = pdef->GetPDGMass()/GeV;
			e_final  += std::sqrt(m*m + p2);
		}

		// Check if we need to resample again...
		double diff = fabs(e_final - e_initial);
		if(e_final!=0. && e_initial!=0. && USE_ENERGY_CORR) energy_diff_coef = e_final / e_initial;
		if(fPrintDebug){
			G4cout<< "# e_initial = " << e_initial << " GeV" << G4endl;
			G4cout<< "# e_final   = " << e_final   << " GeV" << G4endl;
			G4cout<< "# energy_diff_coef = " << energy_diff_coef << G4endl;
		}

		// energy conservation check, if yes
		if(!ENERGY_NON_CONSERVATION_RESAMPLE){
			// ===== NOCHECK ========== NOCHECK ============== NOCHECK ========
			break;
			// ===== NOCHECK ========== NOCHECK ============== NOCHECK ========
		}
		else if(diff<max_energy_diff || diff/e_initial < ENERGY_NON_CONSERVATION_FRACTION_MAX){
			// ===== OK ========== OK ============== OK ========
			forbid_energy_corr = true;
			break; // everything is fine, no need to resample, break the re-sampling loop
			// ===== OK ========== OK ============== OK ========
		}
		else if (resample_attampts<ENERGY_NON_CONSERVATION_FRACTION_MAX_ATTEMPT){
			resample_attampts++;
			G4cout<< G4endl;
			G4cout<< "#==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ====#" << G4endl;
			G4cout<< "#                                                                                  #" << G4endl;
			G4cout<< "# [G4HadronicInelasticModelCRMC::ApplyYourself]: Energy non conservation detected: #" << G4endl;
			G4cout<< "# e_initial = " << e_initial << " GeV"                                                << G4endl;
			G4cout<< "# e_final   = " << e_final   << " GeV"                                                << G4endl;
			G4cout<< "# diff      = " << diff      << " GeV"                                                << G4endl;
			G4cout<< "# Running attempt #" << resample_attampts                                             << G4endl;
			G4cout<< "#                                                                                  #" << G4endl;
			G4cout<< "#==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ====#" << G4endl;
			G4cout<< G4endl;
		}
		else if (max_energy_diff<ENERGY_NON_CONSERVATION_FRACTION_MAX_ENERGYTRY){
			G4cout<< G4endl;
			G4cout<< "#==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ====#" << G4endl;
			G4cout<< "# reached maximum number of attempts = " << ENERGY_NON_CONSERVATION_FRACTION_MAX_ATTEMPT << " ==> increasing twice the energy threshold!" << G4endl;
			max_energy_diff *= 2.;
			G4cout<< "# max_energy_diff = " << max_energy_diff << G4endl;
			G4cout<< "#==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ====#" << G4endl;
			G4cout<< G4endl;
			resample_attampts = 1;
		}
		else{
			G4cout<< G4endl;
			G4cout<< "#==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ====#" << G4endl;
			G4cout<< "# reached maximum number of attempts = " << ENERGY_NON_CONSERVATION_FRACTION_MAX_ATTEMPT << "not resampling any more!"  << G4endl;
			G4cout<< "#==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ==== WARNING ====#" << G4endl;
			G4cout<< G4endl;
			// ===== FAIL ========== FAIL ============== FAIl ========
			break;
			// ===== FAIL ========== FAIL ============== FAIl ========
		}
	}
	// ... finished sampling one interaction
	//=================================================
	
	// ... for DEBUG messages
	double totalenergy = 0;
	double totalz      = 0;
	double eaftertest0 = 0.;
	double eaftertest1 = 0.;
	double eaftertest2 = 0.;

	// save secondary particles for outputa
	for(int i=0; i<gCRMC_data.fNParticles;i++){ 
		//* Keep only final state particles
		// .. (-9 is the beam, 2 is a particle which decayed and 1 is final)
		if (gCRMC_data.fPartStatus[i]!=1) continue;
		
		if(fPrintDebug){
			G4cout<<"\n\nSecondary:"<< G4endl <<
				gCRMC_data.fPartId[i] << G4endl <<
				gCRMC_data.fPartPx[i] << G4endl <<
				gCRMC_data.fPartPy[i] << G4endl <<
				gCRMC_data.fPartPz[i] << G4endl <<
				gCRMC_data.fPartEnergy[i] << "  ENERGY  " << G4endl;
		}

		//G4ParticleDefinition* pdef = fParticleTable->FindParticle(gCRMC_data.fPartId[i]);
		int pdef_errorcode;
		G4ParticleDefinition* pdef = GetParticleDefinition(gCRMC_data.fPartId[i],pdef_errorcode);
		if(!pdef) if(IGNORE_PARTICLE_UNKNOWN_PDGID){
			G4cout<<G4endl;
			G4cout<<"********************************************************************************************************"<<G4endl;
			G4cout<<" -- WARNING ----------------------------------------------------------------------------------- WARNING --  "<<G4endl;
			G4cout<<" [G4HadronicInelasticModelCRMC] Geant4 could not find particle definition for PDG ID = " << gCRMC_data.fPartId[i] << G4endl; 
			G4cout<<" [G4HadronicInelasticModelCRMC] Ignoring this particle. This might cause energy non-conservation!"      << G4endl; 
			G4cout<<" -- WARNING ----------------------------------------------------------------------------------- WARNING --  "<<G4endl;
			G4cout<<"********************************************************************************************************"<<G4endl;
			continue;
		}
		else{
			G4cout<<G4endl;
			G4cout<<"********************************************************************************************************"<<G4endl;
			G4cout<<" -- ERROR ----------------------------------------------------------------------------------- ERROR --  "<<G4endl;
			G4cout<<" [G4HadronicInelasticModelCRMC] Geant4 could not find particle definition for PDG ID = " << gCRMC_data.fPartId[i] << G4endl; 
			G4cout<<" [G4HadronicInelasticModelCRMC] Throwing exception! Please report to: " << ERROR_REPORT_EMAIL   << G4endl; 
			G4cout<<" -- ERROR ----------------------------------------------------------------------------------- ERROR --  "<<G4endl;
			G4cout<<"********************************************************************************************************"<<G4endl;
			throw;
		}


		
		double part_e_corr = 1.;
		double part_p_corr = 1.;
		if(USE_ENERGY_CORR && !forbid_energy_corr && energy_diff_coef!=0){
			part_e_corr = 1./energy_diff_coef;
			double pbefore2 = std::pow(gCRMC_data.fPartPx[i],2) + std::pow(gCRMC_data.fPartPy[i],2) +  std::pow(gCRMC_data.fPartPz[i],2);
			double mass2    = std::pow(pdef->GetPDGMass()/GeV,2);  //std::pow(gCRMC_data.fPartEnergy[i],2) - pbefore2;
			double ebefore2 = pbefore2 + mass2;
			double pafter2  = ebefore2 * part_e_corr * part_e_corr - mass2;
			if(pbefore2) part_p_corr = std::sqrt(std::fabs(pafter2/pbefore2));
			if(fPrintDebug) G4cout<< "part_p_corr="<< part_p_corr << G4endl;
			eaftertest0 += std::sqrt(mass2 + pbefore2);
			eaftertest1 += std::sqrt(mass2 + pafter2);
		}
		
		G4DynamicParticle* part    = new G4DynamicParticle(pdef,G4ThreeVector(
			gCRMC_data.fPartPx[i]*GeV * part_p_corr,
			gCRMC_data.fPartPy[i]*GeV * part_p_corr,
			gCRMC_data.fPartPz[i]*GeV * part_p_corr
		));
		eaftertest2 += part->GetTotalEnergy ();
		finalState->AddSecondary(part);
		totalenergy += gCRMC_data.fPartEnergy[i];
		totalz += gCRMC_data.fPartPz[i];

	}

	if(fPrintDebug){
		G4cout<<"totalenergy (GeV) = " << totalenergy<<G4endl;
		G4cout<<"totalz (GeV)      = " << totalz<<G4endl;
		G4cout<<"initialz (GeV)    = " << p_proj + p_targ <<G4endl;
		G4cout<<"eaftertest0       = " << eaftertest0 <<G4endl;
		G4cout<<"eaftertest1       = " << eaftertest1 <<G4endl;
		G4cout<<"eaftertest2       = " << eaftertest2 <<G4endl;
		G4cout<<"Finishing interaction: "<<G4endl;
		const G4LorentzVector & p1 = aTrack.Get4Momentum ();
		G4cout<< "e=" << p1.e()<< " px=" <<p1.px() << " py=" << p1.py() << " pz="<<p1.pz() << G4endl;
		G4cout<< aTrack.GetDefinition()->GetAtomicNumber() << G4endl;
		G4cout<< aTrack.GetDefinition()->GetPDGCharge() << G4endl;
		G4cout<< targetNucleus.GetA_asInt() << G4endl;
		G4cout<< targetNucleus.GetZ_asInt() << G4endl;
		G4cout<<"Stop interaction"<<G4endl;
		G4cout<<"==============================================\n\n\n\n\n\n"<<G4endl;
	}
	return finalState;
}

G4bool G4HadronicInelasticModelCRMC::IsApplicable (const G4HadProjectile &a, G4Nucleus &b){
	return true;
}

G4ParticleDefinition* G4HadronicInelasticModelCRMC::GetParticleDefinition(long particle_id,int& error_code){ 
	G4ParticleDefinition* pdef = fParticleTable->FindParticle(particle_id);
	error_code = 0;
	if(!pdef && particle_id > CRMC_ION_COEF_0){
		int Z = (particle_id - CRMC_ION_COEF_0)/CRMC_ION_COEF_Z;
		int A = (particle_id - CRMC_ION_COEF_0 - CRMC_ION_COEF_Z*Z)/CRMC_ION_COEF_A;
		if(IsMultiNeutron(Z,A)){
			error_code = PARTICLE_MULTI_NEUTRONS_ERRORCODE;
			pdef = NULL;
		}
		else{
			pdef = fIonTable->GetIon(Z, A);
		}
	}
	return pdef;
}

bool G4HadronicInelasticModelCRMC::IsMultiNeutron(int Z, int A){
	bool result = false;
	if (!Z && A>1){ 
		if(A<= SPLIT_MULTI_NEUTRONS_MAXN){
			result = true;
		}
		else{
			G4cout<<" [G4HadronicInelasticModelCRMC::IsMultiNeutron] ERROR A="<<
				A<<" is higher than "<< SPLIT_MULTI_NEUTRONS_MAXN << 
				" throwing exception!" << G4endl;
			throw;
		}
	}
	return result;
}

void G4HadronicInelasticModelCRMC::SplitMultiNeutrons(CRMCdata& CRMC_data){
	for(int i=0; i<CRMC_data.fNParticles;i++){
		// check if it is a final-state secondary particle
		if (CRMC_data.fPartStatus[i]!=1) continue; 

		int pdef_errorcode;
		G4ParticleDefinition* pdef = GetParticleDefinition(CRMC_data.fPartId[i],pdef_errorcode);
		if(pdef_errorcode!=PARTICLE_MULTI_NEUTRONS_ERRORCODE) continue;

		//
		int particle_id = gCRMC_data.fPartId[i];
		int Z = (particle_id - CRMC_ION_COEF_0)/CRMC_ION_COEF_Z;
		int A = (particle_id - CRMC_ION_COEF_0 - CRMC_ION_COEF_Z*Z)/CRMC_ION_COEF_A;
		if(Z!=0 || A<2){
			G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] ERROR consistency check failed! Throwing exception! " << G4endl;
			throw;
		}

		//
		G4cout<<G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO splitting the floowing particle into neutrons: " << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    Z = " << Z << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    A = " << A << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartId = " << CRMC_data.fPartId[i] << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartPx = " << CRMC_data.fPartPx[i] << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartPy = " << CRMC_data.fPartPy[i] << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartPz = " << CRMC_data.fPartPz[i]  << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartEnergy = " << CRMC_data.fPartEnergy[i]  << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartMass   = " << CRMC_data.fPartMass[i]  << G4endl;
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] INFO    fPartStatus = " << CRMC_data.fPartStatus[i]  << G4endl;
		
		//
		int NEUTRON_PDG_ID = 2112;
		G4ParticleDefinition* p_n_def = fParticleTable->FindParticle(NEUTRON_PDG_ID);
		double m_n   = p_n_def->GetPDGMass()/GeV;
		double e_n   = CRMC_data.fPartEnergy[i]/A;
		int status_n = CRMC_data.fPartStatus[i];
		if(e_n<m_n){
			G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] WARNING neutron energy " << 
				e_n << " lower than neutron mass " <<
				m_n << " assigning e_n = m_n     " << G4endl;
			e_n = m_n;
		}
		double p_tot_before = std::sqrt(
			CRMC_data.fPartPx[i]*CRMC_data.fPartPx[i] + 
			CRMC_data.fPartPy[i]*CRMC_data.fPartPy[i] + 
			CRMC_data.fPartPz[i]*CRMC_data.fPartPz[i] 
		);
		double p_tot_after = std::sqrt(e_n*e_n - m_n*m_n);
		double px_n = 0;
		double py_n = 0;
		double pz_n = 0;
		if (p_tot_before>0. && p_tot_after>0.){
			px_n = CRMC_data.fPartPx[i] * p_tot_after / p_tot_before;
			py_n = CRMC_data.fPartPy[i] * p_tot_after / p_tot_before;
			pz_n = CRMC_data.fPartPz[i] * p_tot_after / p_tot_before;
		}
		for(int j=0;j<A;j++){
			int i_neutron = j ? CRMC_data.fNParticles+j : i;
			CRMC_data.fPartId[i_neutron] = NEUTRON_PDG_ID;
			CRMC_data.fPartPx[i_neutron] = px_n;
			CRMC_data.fPartPy[i_neutron] = py_n;
			CRMC_data.fPartPz[i_neutron] = pz_n;
			CRMC_data.fPartEnergy[i_neutron] =  e_n;
			CRMC_data.fPartMass[i_neutron] = m_n;
			CRMC_data.fPartStatus[i_neutron] = status_n;
		}
		CRMC_data.fNParticles+=A-1;

		//
		G4cout<<" [G4HadronicInelasticModelCRMC::SplitMultiNeutrons] done for a particle. " << G4endl;
		G4cout<<G4endl;
	}
}
