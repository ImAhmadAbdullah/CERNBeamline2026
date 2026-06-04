#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"

#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Trd.hh"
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

#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4TouchableHandle.hh"

#include "G4Event.hh"
#include "G4Threading.hh"
#include "G4Material.hh"
#include "G4VPhysicalVolume.hh"
#include "G4ThreeVector.hh"
#include "G4Isotope.hh"
#include "G4Element.hh"
#include "G4GenericMessenger.hh"
#include "G4Exception.hh"
#include "G4String.hh"
#include "globals.hh"

#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include "QBBC.hh"

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace
{
    // settable at runtime: /proposal/beam/particle, /energy, /particlesPerSpill
    G4String gBeamParticleName = "proton";
    G4double gBeamEnergy = 2.0 * GeV;
    G4double gParticlesPerSpill = 1.0e6;

    constexpr const char* kCsvFileName = "calorimeter.csv";
    constexpr G4double kTargetEMStochasticTermPercent = 12.0;

    constexpr G4double kFrontHalfX = 2.5 * cm;  // 5 cm front face
    constexpr G4double kFrontHalfY = 2.5 * cm;
    constexpr G4double kMidHalfX = 3.5 * cm;  // 7 cm mid face
    constexpr G4double kMidHalfY = 3.5 * cm;
    constexpr G4double kBackHalfX = 5.0 * cm;  // 10 cm back face
    constexpr G4double kBackHalfY = 5.0 * cm;

    constexpr G4double kEMThickness = 6.0 * cm;
    constexpr G4double kHadThickness = 20.0 * cm;
    constexpr G4double kNeuThickness = 2.0 * cm;

    constexpr G4int kHadCells = 10;
    constexpr G4double kHadCellThickness = kHadThickness / kHadCells; // 2 cm per cell
    constexpr G4double kAbsorberThickness = 1.5 * cm;
    constexpr G4double kScintThickness = 0.5 * cm;

    constexpr G4double kWorldHalfSize = 1.0 * m;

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
        return v ? Sanitize(v->GetName()) : "None";
    }

    std::string SafeMaterialName(const G4Material* m)
    {
        return m ? Sanitize(m->GetName()) : "None";
    }

    std::string SafeParticleName(const G4ParticleDefinition* p)
    {
        return p ? Sanitize(p->GetParticleName()) : "Unknown";
    }

    std::string SafeProcessName(const G4VProcess* p)
    {
        return p ? Sanitize(p->GetProcessName()) : "None";
    }

    bool IsActiveVolumeName(const G4String& name)
    {
        return (name == "EM" || name == "Neu" || name.find("HadScint_") == 0);
    }

    G4int HadCellIndexFromName(const G4String& name)
    {
        const std::string s = name;
        if (s.rfind("HadScint_", 0) != 0)
        {
            return -1;
        }

        try
        {
            return static_cast<G4int>(std::stoi(s.substr(9)));
        }
        catch (...)
        {
            return -1;
        }
    }

    G4double BeamEnergyGeV()
    {
        return gBeamEnergy / GeV;
    }

    G4double EMTargetResolutionPercent()
    {
        const G4double eGeV = BeamEnergyGeV();
        return (eGeV > 0.0) ? (kTargetEMStochasticTermPercent / std::sqrt(eGeV)) : 0.0;
    }

    G4double Lerp(const G4double a, const G4double b, const G4double t)
    {
        return a + (b - a) * t;
    }

    struct DepthSlice
    {
        G4double x1;
        G4double x2;
        G4double y1;
        G4double y2;
        G4double zCenter;
        G4double halfZ;
    };

    DepthSlice MakeSlice(const G4double zFront,
        const G4double zBack,
        const G4double totalFrontZ,
        const G4double totalBackZ,
        const G4double halfXFront,
        const G4double halfXBack,
        const G4double halfYFront,
        const G4double halfYBack)
    {
        const G4double t1 = (zFront - totalFrontZ) / (totalBackZ - totalFrontZ);
        const G4double t2 = (zBack - totalFrontZ) / (totalBackZ - totalFrontZ);

        DepthSlice s;
        s.x1 = Lerp(halfXFront, halfXBack, t1);
        s.x2 = Lerp(halfXFront, halfXBack, t2);
        s.y1 = Lerp(halfYFront, halfYBack, t1);
        s.y2 = Lerp(halfYFront, halfYBack, t2);
        s.zCenter = 0.5 * (zFront + zBack);
        s.halfZ = 0.5 * (zBack - zFront);
        return s;
    }
}

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    static G4double GetConverterFaceAreaCm2()
    {
        return (2.0 * kBackHalfX / cm) * (2.0 * kBackHalfY / cm);
    }

    G4VPhysicalVolume* Construct() override
    {
        auto* nist = G4NistManager::Instance();

        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* pbwo4 = nist->FindOrBuildMaterial("G4_PbWO4");
        auto* tin = nist->FindOrBuildMaterial("G4_Sn");
        auto* zinc = nist->FindOrBuildMaterial("G4_Zn");
        auto* iron = nist->FindOrBuildMaterial("G4_Fe");
        auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

        auto* Li6 = new G4Isotope("Li6", 3, 6, 6.015122795 * g / mole);
        auto* F19 = new G4Isotope("F19", 9, 19, 18.998403163 * g / mole);

        auto* elLi6 = new G4Element("Lithium6", "Li", 1);
        elLi6->AddIsotope(Li6, 100. * perCent);

        auto* elF = new G4Element("Fluorine", "F", 1);
        elF->AddIsotope(F19, 100. * perCent);

        auto* li6f = new G4Material("Li6F", 2.54 * g / cm3, 2);
        li6f->AddElement(elLi6, 1);
        li6f->AddElement(elF, 1);

        if (!air || !pbwo4 || !tin || !zinc || !iron || !scint || !li6f)
        {
            G4Exception("DetectorConstruction::Construct()",
                "Mat001",
                FatalException,
                "One or more materials could not be created.");
        }

        auto* solidWorld = new G4Box("World", kWorldHalfSize, kWorldHalfSize, kWorldHalfSize);
        auto* logicWorld = new G4LogicalVolume(solidWorld, air, "World");
        auto* physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld, "World", nullptr, false, 0, true);

        const G4double emFrontZ = -0.5 * (kEMThickness + kHadThickness + kNeuThickness);
        const G4double emBackZ = emFrontZ + kEMThickness;
        const G4double hadFrontZ = emBackZ;
        const G4double hadBackZ = hadFrontZ + kHadThickness;
        const G4double neuFrontZ = hadBackZ;
        const G4double neuBackZ = neuFrontZ + kNeuThickness;
        const G4double zShift = -0.5 * (emFrontZ + neuBackZ);

        auto* solidEM = new G4Trd("EM",
            kFrontHalfX, kMidHalfX,
            kFrontHalfY, kMidHalfY,
            0.5 * kEMThickness);
        auto* logicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0, 0, 0.5 * (emFrontZ + emBackZ) + zShift),
            logicEM, "EM", logicWorld, false, 0, true);

        std::vector<G4LogicalVolume*> hadScintLVs;
        hadScintLVs.reserve(kHadCells);

        for (G4int i = 0; i < kHadCells; ++i)
        {
            const G4double cellFront = hadFrontZ + i * kHadCellThickness;
            const G4double absFront = cellFront;
            const G4double absBack = cellFront + kAbsorberThickness;
            const G4double sciFront = absBack;
            const G4double sciBack = cellFront + kHadCellThickness;

            const auto absSlice = MakeSlice(absFront, absBack,
                hadFrontZ, hadBackZ,
                kMidHalfX, kBackHalfX,
                kMidHalfY, kBackHalfY);
            const auto sciSlice = MakeSlice(sciFront, sciBack,
                hadFrontZ, hadBackZ,
                kMidHalfX, kBackHalfX,
                kMidHalfY, kBackHalfY);

            G4Material* absorberMat = iron;
            G4String absorberTag = "Fe";
            if (i < 3)
            {
                absorberMat = tin;
                absorberTag = "Sn";
            }
            else if (i < 6)
            {
                absorberMat = zinc;
                absorberTag = "Zn";
            }

            const G4String absName = "HadAbs_" + absorberTag + "_" + std::to_string(i);
            auto* solidAbs = new G4Trd(absName,
                absSlice.x1, absSlice.x2,
                absSlice.y1, absSlice.y2,
                absSlice.halfZ);
            auto* logicAbs = new G4LogicalVolume(solidAbs, absorberMat, absName);
            new G4PVPlacement(nullptr,
                G4ThreeVector(0, 0, absSlice.zCenter + zShift),
                logicAbs,
                absName,
                logicWorld, false, i, true);

            const G4String sciName = "HadScint_" + std::to_string(i);
            auto* solidSci = new G4Trd(sciName,
                sciSlice.x1, sciSlice.x2,
                sciSlice.y1, sciSlice.y2,
                sciSlice.halfZ);
            auto* logicSci = new G4LogicalVolume(solidSci, scint, sciName);
            new G4PVPlacement(nullptr,
                G4ThreeVector(0, 0, sciSlice.zCenter + zShift),
                logicSci,
                sciName,
                logicWorld, false, i, true);
            hadScintLVs.push_back(logicSci);
        }

        auto* solidNeu = new G4Trd("Neu",
            kBackHalfX, kBackHalfX,
            kBackHalfY, kBackHalfY,
            0.5 * kNeuThickness);
        auto* logicNeu = new G4LogicalVolume(solidNeu, li6f, "Neu");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0, 0, 0.5 * (neuFrontZ + neuBackZ) + zShift),
            logicNeu, "Neu", logicWorld, false, 0, true);

        logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

        auto* emVis = new G4VisAttributes(G4Colour(1.0, 0.0, 0.0));
        emVis->SetForceSolid(true);
        logicEM->SetVisAttributes(emVis);

        auto* sciVis = new G4VisAttributes(G4Colour(0.0, 1.0, 0.0));
        sciVis->SetForceSolid(true);
        for (auto* lv : hadScintLVs)
        {
            lv->SetVisAttributes(sciVis);
        }

        auto* neuVis = new G4VisAttributes(G4Colour(0.0, 0.0, 1.0));
        neuVis->SetForceSolid(true);
        logicNeu->SetVisAttributes(neuVis);

        auto* snVis = new G4VisAttributes(G4Colour(0.85, 0.65, 0.35));
        snVis->SetForceSolid(true);
        auto* znVis = new G4VisAttributes(G4Colour(0.60, 0.80, 0.40));
        znVis->SetForceSolid(true);
        auto* feVis = new G4VisAttributes(G4Colour(0.55, 0.55, 0.55));
        feVis->SetForceSolid(true);

        for (G4int i = 0; i < logicWorld->GetNoDaughters(); ++i)
        {
            auto* pv = logicWorld->GetDaughter(i);
            if (!pv) continue;
            auto* lv = pv->GetLogicalVolume();
            if (!lv) continue;
            const auto name = lv->GetName();
            if (name.find("HadAbs_Sn_") == 0) lv->SetVisAttributes(snVis);
            else if (name.find("HadAbs_Zn_") == 0) lv->SetVisAttributes(znVis);
            else if (name.find("HadAbs_Fe_") == 0) lv->SetVisAttributes(feVis);
        }

        return physWorld;
    }
};

class EventAction : public G4UserEventAction
{
public:
    EventAction()
    {
        outFile.open(kCsvFileName, std::ios::out);
        outFile << std::fixed << std::setprecision(6);

        outFile
            << "row_type,"
            << "event_id,"
            << "beam_particle,"
            << "beam_energy_MeV,"
            << "beam_energy_GeV,"
            << "particles_per_spill,"
            << "converter_face_area_cm2,"
            << "event_neutron_entries_into_converter,"
            << "event_unique_neutron_tracks_into_converter,"
            << "event_neutron_captures_in_converter,"
            << "event_neutron_fluence_per_cm2_per_event,"
            << "estimated_neutron_fluence_per_cm2_per_spill,"
            << "event_edep_PbWO4_MeV,"
            << "event_edep_HadScint_total_MeV,"
            << "event_edep_Neu_MeV,"
            << "event_total_visible_edep_MeV,"
            << "event_reconstructed_energy_MeV,"
            << "event_energy_response_Erec_over_Ebeam,"
            << "event_energy_bias_MeV,"
            << "events_accumulated_for_resolution,"
            << "running_mean_Erec_MeV,"
            << "running_sigma_Erec_MeV,"
            << "running_energy_resolution_percent,"
            << "target_em_resolution_percent_for_this_beam,"
            << "thermocouple_proxy_capture_count,"
            << "thermocouple_proxy_capture_energy_MeV,"
            << "capture_like_signal_present,"
            << "had_cell0_MeV,"
            << "had_cell1_MeV,"
            << "had_cell2_MeV,"
            << "had_cell3_MeV,"
            << "had_cell4_MeV,"
            << "had_cell5_MeV,"
            << "had_cell6_MeV,"
            << "had_cell7_MeV,"
            << "had_cell8_MeV,"
            << "had_cell9_MeV,"
            << "track_id,"
            << "parent_id,"
            << "step_number,"
            << "particle_name,"
            << "pdg_code,"
            << "charge_e,"
            << "mass_MeV,"
            << "is_neutron,"
            << "creator_process,"
            << "volume_pre,"
            << "volume_post,"
            << "material_pre,"
            << "material_post,"
            << "process_defined_step,"
            << "is_neutron_capture,"
            << "is_capture_in_converter,"
            << "is_neutron_elastic,"
            << "is_neutron_inelastic,"
            << "entered_converter,"
            << "inside_converter,"
            << "edep_total_MeV,"
            << "edep_nonionizing_MeV,"
            << "step_length_mm,"
            << "track_length_mm,"
            << "global_time_pre_ns,"
            << "global_time_post_ns,"
            << "pre_x_mm,"
            << "pre_y_mm,"
            << "pre_z_mm,"
            << "post_x_mm,"
            << "post_y_mm,"
            << "post_z_mm,"
            << "pre_kinetic_MeV,"
            << "post_kinetic_MeV,"
            << "vertex_x_mm,"
            << "vertex_y_mm,"
            << "vertex_z_mm,"
            << "vertex_kinetic_MeV,"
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
        neutronCaptureCount = 0;
        neutronTrackIDsEnteredConverter.clear();
        pendingStepRows.clear();

        edepPbWO4MeV = 0.0;
        edepNeuMeV = 0.0;
        hadCellEdepMeV.fill(0.0);
        thermocoupleProxyCaptureEnergyMeV = 0.0;
    }

    void EndOfEventAction(const G4Event*) override
    {
        G4double hadTotal = 0.0;
        for (const auto e : hadCellEdepMeV)
        {
            hadTotal += e;
        }

        const G4double totalVisible = edepPbWO4MeV + hadTotal + edepNeuMeV;
        const G4double eventRecoE = totalVisible;

        const G4double beamMeV = gBeamEnergy / MeV;
        const G4double eventResponse = (beamMeV > 0.0) ? eventRecoE / beamMeV : 0.0;
        const G4double eventBiasMeV = eventRecoE - beamMeV;

        const G4double areaCm2 = DetectorConstruction::GetConverterFaceAreaCm2();
        const G4double fluencePerCm2PerEvent =
            (areaCm2 > 0.0) ? static_cast<G4double>(neutronEntryCount) / areaCm2 : 0.0;
        const G4double estimatedFluencePerCm2PerSpill = fluencePerCm2PerEvent * gParticlesPerSpill;

        ++resolutionEventCount;
        const G4double delta = eventRecoE - runningMeanErecMeV;
        runningMeanErecMeV += delta / resolutionEventCount;
        const G4double delta2 = eventRecoE - runningMeanErecMeV;
        runningM2Erec += delta * delta2;

        const G4double variance = (resolutionEventCount > 1) ? (runningM2Erec / resolutionEventCount) : 0.0;
        const G4double sigma = (variance > 0.0) ? std::sqrt(variance) : 0.0;
        const G4double runningResolutionPercent =
            (runningMeanErecMeV > 0.0) ? (sigma / runningMeanErecMeV) * 100.0 : 0.0;
        const G4double targetEMResolutionPercent = EMTargetResolutionPercent();
        const G4int captureLikeSignalPresent =
            (neutronCaptureCount > 0 || thermocoupleProxyCaptureEnergyMeV > 0.0) ? 1 : 0;

        WriteEventPrefix("EVENT_SUMMARY",
            fluencePerCm2PerEvent,
            estimatedFluencePerCm2PerSpill,
            hadTotal,
            totalVisible,
            eventRecoE,
            eventResponse,
            eventBiasMeV,
            sigma,
            runningResolutionPercent,
            targetEMResolutionPercent,
            captureLikeSignalPresent);
        WriteBlankStepColumns();
        outFile << "\n";

        for (const auto& row : pendingStepRows)
        {
            WriteEventPrefix("STEP",
                fluencePerCm2PerEvent,
                estimatedFluencePerCm2PerSpill,
                hadTotal,
                totalVisible,
                eventRecoE,
                eventResponse,
                eventBiasMeV,
                sigma,
                runningResolutionPercent,
                targetEMResolutionPercent,
                captureLikeSignalPresent);
            outFile << row << "\n";
        }

        pendingStepRows.clear();
    }

    void RecordNeutronEntryIntoConverter(const G4int trackID)
    {
        ++neutronEntryCount;
        neutronTrackIDsEnteredConverter.insert(trackID);
    }

    void RecordNeutronCaptureInConverter(const G4double captureEdepMeV)
    {
        ++neutronCaptureCount;
        thermocoupleProxyCaptureEnergyMeV += captureEdepMeV;
    }

    void AddPendingStepRow(const std::string& row)
    {
        pendingStepRows.push_back(row);
    }

    void AccumulateVisibleDeposit(const G4String& volumeName, const G4double edepMeV)
    {
        if (edepMeV <= 0.0)
        {
            return;
        }

        if (volumeName == "EM")
        {
            edepPbWO4MeV += edepMeV;
            return;
        }

        if (volumeName == "Neu")
        {
            edepNeuMeV += edepMeV;
            return;
        }

        const G4int idx = HadCellIndexFromName(volumeName);
        if (idx >= 0 && idx < kHadCells)
        {
            hadCellEdepMeV[static_cast<std::size_t>(idx)] += edepMeV;
        }
    }

private:
    void WriteEventPrefix(const char* rowType,
        const G4double fluencePerCm2PerEvent,
        const G4double estimatedFluencePerCm2PerSpill,
        const G4double hadTotal,
        const G4double totalVisible,
        const G4double eventRecoE,
        const G4double eventResponse,
        const G4double eventBiasMeV,
        const G4double sigma,
        const G4double runningResolutionPercent,
        const G4double targetEMResolutionPercent,
        const G4int captureLikeSignalPresent)
    {
        outFile
            << rowType << ","
            << currentEventID << ","
            << Sanitize(gBeamParticleName) << ","
            << (gBeamEnergy / MeV) << ","
            << BeamEnergyGeV() << ","
            << gParticlesPerSpill << ","
            << DetectorConstruction::GetConverterFaceAreaCm2() << ","
            << neutronEntryCount << ","
            << neutronTrackIDsEnteredConverter.size() << ","
            << neutronCaptureCount << ","
            << fluencePerCm2PerEvent << ","
            << estimatedFluencePerCm2PerSpill << ","
            << edepPbWO4MeV << ","
            << hadTotal << ","
            << edepNeuMeV << ","
            << totalVisible << ","
            << eventRecoE << ","
            << eventResponse << ","
            << eventBiasMeV << ","
            << resolutionEventCount << ","
            << runningMeanErecMeV << ","
            << sigma << ","
            << runningResolutionPercent << ","
            << targetEMResolutionPercent << ","
            << neutronCaptureCount << ","
            << thermocoupleProxyCaptureEnergyMeV << ","
            << captureLikeSignalPresent << ","
            << hadCellEdepMeV[0] << ","
            << hadCellEdepMeV[1] << ","
            << hadCellEdepMeV[2] << ","
            << hadCellEdepMeV[3] << ","
            << hadCellEdepMeV[4] << ","
            << hadCellEdepMeV[5] << ","
            << hadCellEdepMeV[6] << ","
            << hadCellEdepMeV[7] << ","
            << hadCellEdepMeV[8] << ","
            << hadCellEdepMeV[9] << ",";
    }

    void WriteBlankStepColumns()
    {
        outFile
            << -1 << ","   // track_id
            << -1 << ","   // parent_id
            << -1 << ","   // step_number
            << "NA,"      // particle_name
            << 0 << ","    // pdg_code
            << 0.0 << ","  // charge_e
            << 0.0 << ","  // mass_MeV
            << 0 << ","    // is_neutron
            << "NA,"      // creator_process
            << "NA,"      // volume_pre
            << "NA,"      // volume_post
            << "NA,"      // material_pre
            << "NA,"      // material_post
            << "NA,"      // process_defined_step
            << 0 << ","    // is_neutron_capture
            << 0 << ","    // is_capture_in_converter
            << 0 << ","    // is_neutron_elastic
            << 0 << ","    // is_neutron_inelastic
            << 0 << ","    // entered_converter
            << 0 << ","    // inside_converter
            << 0.0 << ","  // edep_total_MeV
            << 0.0 << ","  // edep_nonionizing_MeV
            << 0.0 << ","  // step_length_mm
            << 0.0 << ","  // track_length_mm
            << 0.0 << ","  // global_time_pre_ns
            << 0.0 << ","  // global_time_post_ns
            << 0.0 << ","  // pre_x_mm
            << 0.0 << ","  // pre_y_mm
            << 0.0 << ","  // pre_z_mm
            << 0.0 << ","  // post_x_mm
            << 0.0 << ","  // post_y_mm
            << 0.0 << ","  // post_z_mm
            << 0.0 << ","  // pre_kinetic_MeV
            << 0.0 << ","  // post_kinetic_MeV
            << 0.0 << ","  // vertex_x_mm
            << 0.0 << ","  // vertex_y_mm
            << 0.0 << ","  // vertex_z_mm
            << 0.0 << ","  // vertex_kinetic_MeV
            << G4Threading::G4GetThreadId();
    }

private:
    std::ofstream outFile;
    G4int currentEventID = -1;
    G4int neutronEntryCount = 0;
    G4int neutronCaptureCount = 0;
    std::set<G4int> neutronTrackIDsEnteredConverter;
    std::vector<std::string> pendingStepRows;

    G4double edepPbWO4MeV = 0.0;
    G4double edepNeuMeV = 0.0;
    std::array<G4double, kHadCells> hadCellEdepMeV{};
    G4double thermocoupleProxyCaptureEnergyMeV = 0.0;

    G4int resolutionEventCount = 0;
    G4double runningMeanErecMeV = 0.0;
    G4double runningM2Erec = 0.0;
};

class PrimaryGenerator : public G4VUserPrimaryGeneratorAction
{
public:
    PrimaryGenerator()
    {
        gun = new G4ParticleGun(1);
        messenger = new G4GenericMessenger(this, "/proposal/beam/", "Proposal beam controls");
        messenger->DeclareProperty("particle", gBeamParticleName, "Beam particle name");
        messenger->DeclareProperty("energy", gBeamEnergy, "Beam kinetic energy");
        messenger->DeclareProperty("particlesPerSpill", gParticlesPerSpill, "Particles per spill");
    }

    ~PrimaryGenerator() override
    {
        delete messenger;
        delete gun;
    }

    void GeneratePrimaries(G4Event* event) override
    {
        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(gBeamParticleName);
        if (!particle)
        {
            G4Exception("PrimaryGenerator::GeneratePrimaries()",
                "Beam001",
                FatalException,
                "Requested beam particle was not found.");
        }

        gun->SetParticleDefinition(particle);
        gun->SetParticleEnergy(gBeamEnergy);
        gun->SetParticlePosition(G4ThreeVector(0, 0, -40.0 * cm));
        gun->SetParticleMomentumDirection(G4ThreeVector(0, 0, 1));
        gun->GeneratePrimaryVertex(event);
    }

private:
    G4ParticleGun* gun = nullptr;
    G4GenericMessenger* messenger = nullptr;
};

class SteppingAction : public G4UserSteppingAction
{
public:
    explicit SteppingAction(EventAction* eventAction)
        : fEventAction(eventAction)
    {
    }

    void UserSteppingAction(const G4Step* step) override
    {
        if (!step || !fEventAction)
        {
            return;
        }

        const auto* track = step->GetTrack();
        const auto* pre = step->GetPreStepPoint();
        const auto* post = step->GetPostStepPoint();
        if (!track || !pre || !post)
        {
            return;
        }

        const auto* particle = track->GetParticleDefinition();
        const bool isNeutron = (particle && particle->GetParticleName() == "neutron");
        const G4double edepMeV = step->GetTotalEnergyDeposit() / MeV;

        const auto* preVol = pre->GetPhysicalVolume();
        const auto* postVol = post->GetPhysicalVolume();
        const auto* preMat = pre->GetMaterial();
        const auto* postMat = post->GetMaterial();

        if (preVol && IsActiveVolumeName(preVol->GetName()))
        {
            fEventAction->AccumulateVisibleDeposit(preVol->GetName(), edepMeV);
        }

        const auto* proc = post->GetProcessDefinedStep();
        const std::string procName = SafeProcessName(proc);

        const bool isNeutronCapture =
            isNeutron && proc && proc->GetProcessName() == "nCapture";
        const bool isNeutronElastic =
            isNeutron && proc &&
            (proc->GetProcessName() == "hadElastic" || proc->GetProcessName() == "neutronElastic");
        const bool isNeutronInelastic =
            isNeutron && proc &&
            (proc->GetProcessName() == "neutronInelastic" || proc->GetProcessName() == "hadInelastic");

        const bool enteredConverter =
            isNeutron &&
            postVol && postVol->GetName() == "Neu" &&
            post->GetStepStatus() == fGeomBoundary &&
            !(preVol && preVol->GetName() == "Neu");

        const bool insideConverter =
            ((preVol && preVol->GetName() == "Neu") ||
                (postVol && postVol->GetName() == "Neu"));

        const bool isCaptureInConverter = isNeutronCapture && insideConverter;

        if (enteredConverter)
        {
            fEventAction->RecordNeutronEntryIntoConverter(track->GetTrackID());
        }
        if (isCaptureInConverter)
        {
            fEventAction->RecordNeutronCaptureInConverter(edepMeV);
        }

        const bool shouldLog =
            isNeutron ||
            edepMeV > 0.0 ||
            enteredConverter ||
            isCaptureInConverter ||
            (preVol && IsActiveVolumeName(preVol->GetName())) ||
            (postVol && IsActiveVolumeName(postVol->GetName()));

        if (!shouldLog)
        {
            return;
        }

        const auto prePos = pre->GetPosition();
        const auto postPos = post->GetPosition();
        const auto vtxPos = track->GetVertexPosition();

        std::ostringstream row;
        row << std::fixed << std::setprecision(6);
        row
            << track->GetTrackID() << ","
            << track->GetParentID() << ","
            << track->GetCurrentStepNumber() << ","
            << SafeParticleName(particle) << ","
            << (particle ? particle->GetPDGEncoding() : 0) << ","
            << (particle ? particle->GetPDGCharge() / eplus : 0.0) << ","
            << (particle ? particle->GetPDGMass() / MeV : 0.0) << ","
            << (isNeutron ? 1 : 0) << ","
            << SafeProcessName(track->GetCreatorProcess()) << ","
            << SafeVolumeName(preVol) << ","
            << SafeVolumeName(postVol) << ","
            << SafeMaterialName(preMat) << ","
            << SafeMaterialName(postMat) << ","
            << procName << ","
            << (isNeutronCapture ? 1 : 0) << ","
            << (isCaptureInConverter ? 1 : 0) << ","
            << (isNeutronElastic ? 1 : 0) << ","
            << (isNeutronInelastic ? 1 : 0) << ","
            << (enteredConverter ? 1 : 0) << ","
            << (insideConverter ? 1 : 0) << ","
            << edepMeV << ","
            << step->GetNonIonizingEnergyDeposit() / MeV << ","
            << step->GetStepLength() / mm << ","
            << track->GetTrackLength() / mm << ","
            << pre->GetGlobalTime() / ns << ","
            << post->GetGlobalTime() / ns << ","
            << prePos.x() / mm << ","
            << prePos.y() / mm << ","
            << prePos.z() / mm << ","
            << postPos.x() / mm << ","
            << postPos.y() / mm << ","
            << postPos.z() / mm << ","
            << pre->GetKineticEnergy() / MeV << ","
            << post->GetKineticEnergy() / MeV << ","
            << vtxPos.x() / mm << ","
            << vtxPos.y() / mm << ","
            << vtxPos.z() / mm << ","
            << track->GetVertexKineticEnergy() / MeV << ","
            << G4Threading::G4GetThreadId();

        fEventAction->AddPendingStepRow(row.str());
    }

private:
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

    if (argc == 1)
    {
        auto* ui = new G4UIExecutive(argc, argv);
        ui->SessionStart();
        delete ui;
    }
    else
    {
        G4String command = "/control/execute ";
        UImanager->ApplyCommand(command + G4String(argv[1]));
    }

    delete visManager;
    delete runManager;
    return 0;
}
