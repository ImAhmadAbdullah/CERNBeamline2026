#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"

#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"

#include "G4VUserDetectorConstruction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserEventAction.hh"

#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"

#include "G4SDManager.hh"
#include "G4VSensitiveDetector.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4TouchableHandle.hh"
#include "G4TouchableHistory.hh"

#include "G4Event.hh"
#include "G4Threading.hh"
#include "G4Material.hh"
#include "G4VPhysicalVolume.hh"
#include "G4ThreeVector.hh"
#include "G4Isotope.hh"
#include "G4Element.hh"

#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include "QBBC.hh"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace
{
    // multiply per-event fluence by this to get n/cm²/s
    constexpr G4double kPrimaryRateHz = 1.0e6;

    constexpr G4double kPrimaryEnergyMeV = 1000.0;

    std::string Sanitize(const G4String& s)
    {
        std::string out = s;
        for (char& c : out)
        {
            if (c == ',' || c == '\n' || c == '\r')
            {
                c = '_';
            }
        }
        return out;
    }

    std::string SafeVolumeName(const G4VPhysicalVolume* v)
    {
        if (!v) return "None";
        return Sanitize(v->GetName());
    }

    std::string SafeMaterialName(const G4Material* m)
    {
        if (!m) return "None";
        return Sanitize(m->GetName());
    }

    std::string SafeParticleName(const G4ParticleDefinition* p)
    {
        if (!p) return "Unknown";
        return Sanitize(p->GetParticleName());
    }

    std::string SafeProcessName(const G4VProcess* p)
    {
        if (!p) return "None";
        return Sanitize(p->GetProcessName());
    }

    std::string StepStatusToString(G4StepStatus status)
    {
        switch (status)
        {
            case fWorldBoundary:         return "fWorldBoundary";
            case fGeomBoundary:          return "fGeomBoundary";
            case fAtRestDoItProc:        return "fAtRestDoItProc";
            case fAlongStepDoItProc:     return "fAlongStepDoItProc";
            case fPostStepDoItProc:      return "fPostStepDoItProc";
            case fUserDefinedLimit:      return "fUserDefinedLimit";
            case fExclusivelyForcedProc: return "fExclusivelyForcedProc";
            case fUndefined:             return "fUndefined";
            default:                     return "Unknown";
        }
    }

    std::string TrackStatusToString(G4TrackStatus status)
    {
        switch (status)
        {
            case fAlive:                   return "fAlive";
            case fStopButAlive:            return "fStopButAlive";
            case fStopAndKill:             return "fStopAndKill";
            case fKillTrackAndSecondaries: return "fKillTrackAndSecondaries";
            case fSuspend:                 return "fSuspend";
            case fPostponeToNextEvent:     return "fPostponeToNextEvent";
            default:                       return "Unknown";
        }
    }
}

class CaloSD : public G4VSensitiveDetector
{
public:
    explicit CaloSD(const G4String& name)
        : G4VSensitiveDetector(name) {}

    G4bool ProcessHits(G4Step* step, G4TouchableHistory*) override
    {
        if (!step) return false;

        const G4double edep = step->GetTotalEnergyDeposit();
        if (edep > 0.0)
        {
            std::cout << "Energy deposit in " << GetName()
                      << ": " << edep / MeV << " MeV" << std::endl;
        }
        return true;
    }
};

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    G4LogicalVolume* logicWorld = nullptr;
    G4LogicalVolume* logicEM = nullptr;
    G4LogicalVolume* logicSteel = nullptr;
    G4LogicalVolume* logicScint = nullptr;
    G4LogicalVolume* logicNeu = nullptr;

    static constexpr G4double kNeuHalfX = 5.0 * cm;
    static constexpr G4double kNeuHalfY = 5.0 * cm;

    static G4double GetNeuFaceAreaCm2()
    {
        return (2.0 * kNeuHalfX / cm) * (2.0 * kNeuHalfY / cm);
    }

    G4VPhysicalVolume* Construct() override
    {
        auto* nist = G4NistManager::Instance();

        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* pbwo4 = nist->FindOrBuildMaterial("G4_PbWO4");
        auto* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
        auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

        auto* B10 = new G4Isotope("B10", 5, 10, 10.012937 * g / mole);
        auto* elB10 = new G4Element("Boron10", "B", 1);
        elB10->AddIsotope(B10, 100. * perCent);

        auto* boronScint = new G4Material("BoronScint", 1.05 * g / cm3, 2);
        boronScint->AddMaterial(scint, 95. * perCent);
        boronScint->AddElement(elB10, 5. * perCent);

        if (!air || !pbwo4 || !steel || !scint || !boronScint)
        {
            G4Exception("DetectorConstruction::Construct()",
                        "Mat001",
                        FatalException,
                        "One or more materials could not be created.");
        }

        const G4double world_size = 1.0 * m;

        auto* solidWorld = new G4Box("World",
                                     world_size / 2.0,
                                     world_size / 2.0,
                                     world_size / 2.0);

        logicWorld = new G4LogicalVolume(solidWorld, air, "World");

        auto* physWorld = new G4PVPlacement(
            nullptr, G4ThreeVector(), logicWorld, "World", nullptr, false, 0
        );

        auto* solidEM = new G4Box("EM", 2.5 * cm, 2.5 * cm, 3.0 * cm);
        logicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");
        new G4PVPlacement(
            nullptr, G4ThreeVector(0, 0, -15.0 * cm),
            logicEM, "EM", logicWorld, false, 0
        );

        auto* solidSteel = new G4Box("Steel", 3.5 * cm, 3.5 * cm, 10.0 * cm);
        logicSteel = new G4LogicalVolume(solidSteel, steel, "Steel");
        new G4PVPlacement(
            nullptr, G4ThreeVector(0, 0, -4.0 * cm),
            logicSteel, "Steel", logicWorld, false, 0
        );

        auto* solidScint = new G4Box("Scint", 3.5 * cm, 3.5 * cm, 2.0 * cm);
        logicScint = new G4LogicalVolume(solidScint, scint, "Scint");
        new G4PVPlacement(
            nullptr, G4ThreeVector(0, 0, 8.0 * cm),
            logicScint, "Scint", logicWorld, false, 0
        );

        auto* solidNeu = new G4Box("Neu", kNeuHalfX, kNeuHalfY, 1.0 * cm);
        logicNeu = new G4LogicalVolume(solidNeu, boronScint, "Neu");
        new G4PVPlacement(
            nullptr, G4ThreeVector(0, 0, 12.0 * cm),
            logicNeu, "Neu", logicWorld, false, 0
        );

        logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

        auto* emVis = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0));
        emVis->SetForceSolid(true);
        logicEM->SetVisAttributes(emVis);

        auto* steelVis = new G4VisAttributes(G4Colour(0.55, 0.55, 0.55));
        steelVis->SetForceSolid(true);
        logicSteel->SetVisAttributes(steelVis);

        auto* scintVis = new G4VisAttributes(G4Colour(0.0, 1.0, 0.0));
        scintVis->SetForceSolid(true);
        logicScint->SetVisAttributes(scintVis);

        auto* neuVis = new G4VisAttributes(G4Colour(0.0, 0.0, 1.0));
        neuVis->SetForceSolid(true);
        logicNeu->SetVisAttributes(neuVis);

        return physWorld;
    }

    void ConstructSDandField() override
    {
        auto* sdManager = G4SDManager::GetSDMpointer();
        auto* caloSD = new CaloSD("CalorimeterSD");
        sdManager->AddNewDetector(caloSD);

        SetSensitiveDetector(logicEM, caloSD);
        SetSensitiveDetector(logicScint, caloSD);
        SetSensitiveDetector(logicNeu, caloSD);
    }
};

class EventAction : public G4UserEventAction
{
public:
    EventAction()
    {
        outFile.open("all_neutron_analysis.csv", std::ios::out);
        outFile << std::fixed << std::setprecision(6);

        outFile
            << "event_id,"
            << "primaries_in_event,"
            << "primary_rate_hz,"
            << "neu_face_area_cm2,"
            << "event_neutron_entries_into_neu,"
            << "event_unique_neutron_tracks_into_neu,"
            << "event_neutron_fluence_per_cm2,"
            << "event_neutron_flux_n_per_cm2_s,"
            << "event_total_edep_MeV,"
            << "event_total_edep_EM_MeV,"
            << "event_total_edep_Steel_MeV,"
            << "event_total_edep_Scint_MeV,"
            << "event_total_edep_Neu_MeV,"
            << "event_reconstructed_energy_MeV,"
            << "event_energy_response_Erec_over_Ebeam,"
            << "event_energy_bias_MeV,"
            << "events_accumulated_for_resolution,"
            << "running_mean_Erec_MeV,"
            << "running_sigma_Erec_MeV,"
            << "running_energy_resolution_sigma_over_mean_percent,"
            << "track_id,"
            << "parent_id,"
            << "step_number,"
            << "particle_name,"
            << "pdg_code,"
            << "charge_e,"
            << "mass_MeV,"
            << "is_neutron,"
            << "creator_process,"
            << "track_status,"
            << "volume_pre,"
            << "volume_post,"
            << "material_pre,"
            << "material_post,"
            << "copy_no_pre,"
            << "copy_no_post,"
            << "touchable_depth_pre,"
            << "touchable_depth_post,"
            << "step_status_pre,"
            << "step_status_post,"
            << "process_defined_step,"
            << "is_neutron_capture,"
            << "is_capture_in_neu,"
            << "is_neutron_elastic,"
            << "is_neutron_inelastic,"
            << "entered_neu,"
            << "inside_neu,"
            << "edep_total_MeV,"
            << "edep_nonionizing_MeV,"
            << "step_length_mm,"
            << "track_length_mm,"
            << "delta_time_ns,"
            << "global_time_pre_ns,"
            << "global_time_post_ns,"
            << "local_time_pre_ns,"
            << "local_time_post_ns,"
            << "proper_time_pre_ns,"
            << "proper_time_post_ns,"
            << "pre_x_mm,"
            << "pre_y_mm,"
            << "pre_z_mm,"
            << "post_x_mm,"
            << "post_y_mm,"
            << "post_z_mm,"
            << "delta_x_mm,"
            << "delta_y_mm,"
            << "delta_z_mm,"
            << "pre_kinetic_MeV,"
            << "post_kinetic_MeV,"
            << "delta_kinetic_MeV,"
            << "pre_totalE_MeV,"
            << "post_totalE_MeV,"
            << "pre_px_MeV,"
            << "pre_py_MeV,"
            << "pre_pz_MeV,"
            << "post_px_MeV,"
            << "post_py_MeV,"
            << "post_pz_MeV,"
            << "pre_pmag_MeV,"
            << "post_pmag_MeV,"
            << "dir_pre_x,"
            << "dir_pre_y,"
            << "dir_pre_z,"
            << "dir_post_x,"
            << "dir_post_y,"
            << "dir_post_z,"
            << "beta_pre,"
            << "beta_post,"
            << "gamma_pre,"
            << "gamma_post,"
            << "vertex_x_mm,"
            << "vertex_y_mm,"
            << "vertex_z_mm,"
            << "vertex_kinetic_MeV,"
            << "vertex_dir_x,"
            << "vertex_dir_y,"
            << "vertex_dir_z,"
            << "thread_id"
            << "\n";
    }

    ~EventAction() override
    {
        if (outFile.is_open())
        {
            outFile.close();
        }
    }

    void BeginOfEventAction(const G4Event* event) override
    {
        currentEventID = event ? event->GetEventID() : -1;
        neutronEntryCount = 0;
        neutronTrackIDsEnteredNeu.clear();
        pendingRows.clear();

        eventTotalEdepMeV = 0.0;
        eventEdepEMMeV = 0.0;
        eventEdepSteelMeV = 0.0;
        eventEdepScintMeV = 0.0;
        eventEdepNeuMeV = 0.0;
    }

    void EndOfEventAction(const G4Event*) override
    {
        const G4double areaCm2 = DetectorConstruction::GetNeuFaceAreaCm2();
        const G4double fluencePerCm2 =
            (areaCm2 > 0.0) ? static_cast<G4double>(neutronEntryCount) / areaCm2 : 0.0;
        const G4double fluxNPerCm2S = fluencePerCm2 * kPrimaryRateHz;

        const G4double eventRecoE = eventTotalEdepMeV;
        const G4double eventResponse = (kPrimaryEnergyMeV > 0.0) ? eventRecoE / kPrimaryEnergyMeV : 0.0;
        const G4double eventBiasMeV = eventRecoE - kPrimaryEnergyMeV;

        ++resolutionN;
        const G4double delta = eventRecoE - resolutionMean;
        resolutionMean += delta / resolutionN;
        const G4double delta2 = eventRecoE - resolutionMean;
        resolutionM2 += delta * delta2;

        const G4double variance = (resolutionN > 1) ? resolutionM2 / resolutionN : 0.0;
        const G4double sigma = (variance > 0.0) ? std::sqrt(variance) : 0.0;
        const G4double resolutionPercent = (resolutionMean > 0.0) ? (sigma / resolutionMean) * 100.0 : 0.0;

        for (const auto& row : pendingRows)
        {
            outFile
                << currentEventID << ","
                << 1 << ","
                << kPrimaryRateHz << ","
                << areaCm2 << ","
                << neutronEntryCount << ","
                << neutronTrackIDsEnteredNeu.size() << ","
                << fluencePerCm2 << ","
                << fluxNPerCm2S << ","
                << eventTotalEdepMeV << ","
                << eventEdepEMMeV << ","
                << eventEdepSteelMeV << ","
                << eventEdepScintMeV << ","
                << eventEdepNeuMeV << ","
                << eventRecoE << ","
                << eventResponse << ","
                << eventBiasMeV << ","
                << resolutionN << ","
                << resolutionMean << ","
                << sigma << ","
                << resolutionPercent << ","
                << row
                << "\n";
        }
        pendingRows.clear();
    }

    void RecordNeutronEntryIntoNeu(G4int trackID)
    {
        ++neutronEntryCount;
        neutronTrackIDsEnteredNeu.insert(trackID);
    }

    void AddPendingRow(const std::string& row)
    {
        pendingRows.push_back(row);
    }

    void AccumulateEnergyDeposit(const G4String& volumeName, G4double edepMeV)
    {
        if (edepMeV <= 0.0) return;

        eventTotalEdepMeV += edepMeV;

        if (volumeName == "EM")
        {
            eventEdepEMMeV += edepMeV;
        }
        else if (volumeName == "Steel")
        {
            eventEdepSteelMeV += edepMeV;
        }
        else if (volumeName == "Scint")
        {
            eventEdepScintMeV += edepMeV;
        }
        else if (volumeName == "Neu")
        {
            eventEdepNeuMeV += edepMeV;
        }
    }

private:
    std::ofstream outFile;
    G4int currentEventID = -1;
    G4int neutronEntryCount = 0;
    std::set<G4int> neutronTrackIDsEnteredNeu;
    std::vector<std::string> pendingRows;

    G4double eventTotalEdepMeV = 0.0;
    G4double eventEdepEMMeV = 0.0;
    G4double eventEdepSteelMeV = 0.0;
    G4double eventEdepScintMeV = 0.0;
    G4double eventEdepNeuMeV = 0.0;

    G4int resolutionN = 0;
    G4double resolutionMean = 0.0;
    G4double resolutionM2 = 0.0;
};

class PrimaryGenerator : public G4VUserPrimaryGeneratorAction
{
public:
    PrimaryGenerator()
    {
        gun = new G4ParticleGun(1);

        auto* particle =
            G4ParticleTable::GetParticleTable()->FindParticle("proton");

        gun->SetParticleDefinition(particle);
        gun->SetParticleEnergy(1.0 * GeV);
        gun->SetParticlePosition(G4ThreeVector(0, 0, -50.0 * cm));
        gun->SetParticleMomentumDirection(G4ThreeVector(0, 0, 1));
    }

    ~PrimaryGenerator() override
    {
        delete gun;
    }

    void GeneratePrimaries(G4Event* event) override
    {
        gun->GeneratePrimaryVertex(event);
    }

private:
    G4ParticleGun* gun = nullptr;
};

class SteppingAction : public G4UserSteppingAction
{
public:
    explicit SteppingAction(EventAction* evtAction)
        : captureCount(0), fEventAction(evtAction)
    {
    }

    ~SteppingAction() override
    {
        std::cout << "Total neutron captures in Neu: " << captureCount << std::endl;
    }

    void UserSteppingAction(const G4Step* step) override
    {
        if (!step) return;

        const G4Track* track = step->GetTrack();
        const G4StepPoint* pre = step->GetPreStepPoint();
        const G4StepPoint* post = step->GetPostStepPoint();

        const G4ParticleDefinition* particle =
            track ? track->GetParticleDefinition() : nullptr;

        const G4bool isNeutron =
            (particle && particle->GetParticleName() == "neutron");

        const G4double edepMeV = step->GetTotalEnergyDeposit() / MeV;

        // edep must be summed before the row filter so Erec stays correct
        if (fEventAction && pre)
        {
            const G4VPhysicalVolume* preVolForE = pre->GetPhysicalVolume();
            if (preVolForE)
            {
                fEventAction->AccumulateEnergyDeposit(preVolForE->GetName(), edepMeV);
            }
        }

        if (!isNeutron && (edepMeV <= 0.0 || edepMeV > 6.0))
        {
            return;
        }

        const G4VPhysicalVolume* preVol =
            pre ? pre->GetPhysicalVolume() : nullptr;
        const G4VPhysicalVolume* postVol =
            post ? post->GetPhysicalVolume() : nullptr;

        const G4Material* preMat =
            pre ? pre->GetMaterial() : nullptr;
        const G4Material* postMat =
            post ? post->GetMaterial() : nullptr;

        const G4ThreeVector prePos =
            pre ? pre->GetPosition() : G4ThreeVector();
        const G4ThreeVector postPos =
            post ? post->GetPosition() : G4ThreeVector();

        const G4ThreeVector preMom =
            pre ? pre->GetMomentum() : G4ThreeVector();
        const G4ThreeVector postMom =
            post ? post->GetMomentum() : G4ThreeVector();

        const G4ThreeVector preDir =
            pre ? pre->GetMomentumDirection() : G4ThreeVector();
        const G4ThreeVector postDir =
            post ? post->GetMomentumDirection() : G4ThreeVector();

        const G4ThreeVector vtxPos =
            track ? track->GetVertexPosition() : G4ThreeVector();
        const G4ThreeVector vtxDir =
            track ? track->GetVertexMomentumDirection() : G4ThreeVector();

        const int preCopyNo =
            (pre && pre->GetTouchableHandle())
                ? pre->GetTouchableHandle()->GetCopyNumber()
                : -1;

        const int postCopyNo =
            (post && post->GetTouchableHandle())
                ? post->GetTouchableHandle()->GetCopyNumber()
                : -1;

        const int preDepth =
            (pre && pre->GetTouchableHandle())
                ? pre->GetTouchableHandle()->GetHistoryDepth()
                : -1;

        const int postDepth =
            (post && post->GetTouchableHandle())
                ? post->GetTouchableHandle()->GetHistoryDepth()
                : -1;

        const G4VProcess* proc =
            post ? post->GetProcessDefinedStep() : nullptr;
        const std::string procName = SafeProcessName(proc);

        const bool isNeutronCapture =
            isNeutron && proc && proc->GetProcessName() == "nCapture";

        const bool isNeutronElastic =
            isNeutron && proc &&
            (proc->GetProcessName() == "hadElastic" ||
             proc->GetProcessName() == "neutronElastic");

        const bool isNeutronInelastic =
            isNeutron && proc &&
            (proc->GetProcessName() == "neutronInelastic" ||
             proc->GetProcessName() == "protonInelastic" ||
             proc->GetProcessName() == "hadInelastic");

        const bool enteredNeu =
            isNeutron &&
            postVol && postVol->GetName() == "Neu" &&
            post && post->GetStepStatus() == fGeomBoundary;

        const bool insideNeu =
            ((preVol && preVol->GetName() == "Neu") ||
             (postVol && postVol->GetName() == "Neu"));

        const bool isCaptureInNeu = isNeutronCapture && insideNeu;

        if (enteredNeu && fEventAction && track)
        {
            fEventAction->RecordNeutronEntryIntoNeu(track->GetTrackID());
        }

        if (isCaptureInNeu)
        {
            ++captureCount;
        }

        std::ostringstream row;
        row << std::fixed << std::setprecision(6);
        row
            << (track ? track->GetTrackID() : -1) << ","
            << (track ? track->GetParentID() : -1) << ","
            << (track ? track->GetCurrentStepNumber() : -1) << ","
            << SafeParticleName(particle) << ","
            << (particle ? particle->GetPDGEncoding() : 0) << ","
            << (particle ? particle->GetPDGCharge() / eplus : 0.0) << ","
            << (particle ? particle->GetPDGMass() / MeV : 0.0) << ","
            << (isNeutron ? 1 : 0) << ","
            << SafeProcessName(track ? track->GetCreatorProcess() : nullptr) << ","
            << TrackStatusToString(track ? track->GetTrackStatus() : fStopAndKill) << ","
            << SafeVolumeName(preVol) << ","
            << SafeVolumeName(postVol) << ","
            << SafeMaterialName(preMat) << ","
            << SafeMaterialName(postMat) << ","
            << preCopyNo << ","
            << postCopyNo << ","
            << preDepth << ","
            << postDepth << ","
            << StepStatusToString(pre ? pre->GetStepStatus() : fUndefined) << ","
            << StepStatusToString(post ? post->GetStepStatus() : fUndefined) << ","
            << procName << ","
            << (isNeutronCapture ? 1 : 0) << ","
            << (isCaptureInNeu ? 1 : 0) << ","
            << (isNeutronElastic ? 1 : 0) << ","
            << (isNeutronInelastic ? 1 : 0) << ","
            << (enteredNeu ? 1 : 0) << ","
            << (insideNeu ? 1 : 0) << ","
            << edepMeV << ","
            << step->GetNonIonizingEnergyDeposit() / MeV << ","
            << step->GetStepLength() / mm << ","
            << (track ? track->GetTrackLength() / mm : 0.0) << ","
            << ((pre && post) ? (post->GetGlobalTime() - pre->GetGlobalTime()) / ns : 0.0) << ","
            << (pre ? pre->GetGlobalTime() / ns : 0.0) << ","
            << (post ? post->GetGlobalTime() / ns : 0.0) << ","
            << (pre ? pre->GetLocalTime() / ns : 0.0) << ","
            << (post ? post->GetLocalTime() / ns : 0.0) << ","
            << (pre ? pre->GetProperTime() / ns : 0.0) << ","
            << (post ? post->GetProperTime() / ns : 0.0) << ","
            << prePos.x() / mm << ","
            << prePos.y() / mm << ","
            << prePos.z() / mm << ","
            << postPos.x() / mm << ","
            << postPos.y() / mm << ","
            << postPos.z() / mm << ","
            << (postPos.x() - prePos.x()) / mm << ","
            << (postPos.y() - prePos.y()) / mm << ","
            << (postPos.z() - prePos.z()) / mm << ","
            << (pre ? pre->GetKineticEnergy() / MeV : 0.0) << ","
            << (post ? post->GetKineticEnergy() / MeV : 0.0) << ","
            << ((pre && post) ? (post->GetKineticEnergy() - pre->GetKineticEnergy()) / MeV : 0.0) << ","
            << (pre ? pre->GetTotalEnergy() / MeV : 0.0) << ","
            << (post ? post->GetTotalEnergy() / MeV : 0.0) << ","
            << preMom.x() / MeV << ","
            << preMom.y() / MeV << ","
            << preMom.z() / MeV << ","
            << postMom.x() / MeV << ","
            << postMom.y() / MeV << ","
            << postMom.z() / MeV << ","
            << preMom.mag() / MeV << ","
            << postMom.mag() / MeV << ","
            << preDir.x() << ","
            << preDir.y() << ","
            << preDir.z() << ","
            << postDir.x() << ","
            << postDir.y() << ","
            << postDir.z() << ","
            << (pre ? pre->GetBeta() : 0.0) << ","
            << (post ? post->GetBeta() : 0.0) << ","
            << (pre ? pre->GetGamma() : 0.0) << ","
            << (post ? post->GetGamma() : 0.0) << ","
            << vtxPos.x() / mm << ","
            << vtxPos.y() / mm << ","
            << vtxPos.z() / mm << ","
            << (track ? track->GetVertexKineticEnergy() / MeV : 0.0) << ","
            << vtxDir.x() << ","
            << vtxDir.y() << ","
            << vtxDir.z() << ","
            << G4Threading::G4GetThreadId();

        if (fEventAction)
        {
            fEventAction->AddPendingRow(row.str());
        }
    }

private:
    G4int captureCount;
    EventAction* fEventAction = nullptr;
};

class ActionInitialization : public G4VUserActionInitialization
{
public:
    void Build() const override
    {
        auto* eventAction = new EventAction();
        SetUserAction(new PrimaryGenerator());
        SetUserAction(eventAction);
        SetUserAction(new SteppingAction(eventAction));
    }
};

int main(int argc, char** argv)
{
    auto* runManager =
        G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);

    runManager->SetUserInitialization(new DetectorConstruction());
    runManager->SetUserInitialization(new QBBC());
    runManager->SetUserInitialization(new ActionInitialization());

    runManager->Initialize();

    auto* visManager = new G4VisExecutive();
    visManager->Initialize();

    auto* ui = new G4UIExecutive(argc, argv);

    auto* UImanager = G4UImanager::GetUIpointer();
    UImanager->ApplyCommand("/vis/open OGL");
    UImanager->ApplyCommand("/vis/drawVolume");
    UImanager->ApplyCommand("/vis/viewer/set/style surface");
    UImanager->ApplyCommand("/vis/viewer/set/hiddenEdge 1");
    UImanager->ApplyCommand("/vis/scene/add/axes 0 0 0 20 cm");
    UImanager->ApplyCommand("/tracking/storeTrajectory 1");
    UImanager->ApplyCommand("/vis/scene/add/trajectories smooth");
    UImanager->ApplyCommand("/vis/viewer/set/viewpointThetaPhi 60 30");
    UImanager->ApplyCommand("/vis/viewer/zoom 1.5");
    UImanager->ApplyCommand("/vis/viewer/refresh");

    ui->SessionStart();

    delete ui;
    delete visManager;
    delete runManager;
    return 0;
}
