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
#include "G4UserRunAction.hh"

#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"

#include "G4SDManager.hh"
#include "G4VSensitiveDetector.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4Event.hh"
#include "G4Run.hh"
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
#include <limits>
#include <set>
#include <string>
#include <vector>

namespace
{
    constexpr const char* kBeamParticleName = "proton";
    constexpr G4double kBeamEnergy = 2.0 * GeV;

    constexpr G4double kParticlesPerSpill = 1.0e6;
    constexpr G4double kSpillDuration = 0.4 * s;

    constexpr const char* kCsvFileName = "paper_final_results.csv";

    constexpr G4double kTargetStochasticTermPercent = 12.0;
    constexpr G4double kUniformReferenceStochasticTermPercent = 13.64;

    constexpr G4double kFrontHalfX = 2.5 * cm;
    constexpr G4double kFrontHalfY = 2.5 * cm;
    constexpr G4double kMidHalfX = 3.5 * cm;
    constexpr G4double kMidHalfY = 3.5 * cm;
    constexpr G4double kBackHalfX = 5.0 * cm;
    constexpr G4double kBackHalfY = 5.0 * cm;

    constexpr G4double kEMThickness = 6.0 * cm;
    constexpr G4double kHadThickness = 20.0 * cm;
    constexpr G4double kLayer3Thickness = 4.0 * cm;

    constexpr G4int    kHadCells = 10;
    constexpr G4double kHadCellThickness = kHadThickness / kHadCells;
    constexpr G4double kSteelThickness = 1.5 * cm;
    constexpr G4double kHadScintThickness = kHadCellThickness - kSteelThickness;

    constexpr G4double kBoronSheetThickness = 1.0 * mm;
    constexpr G4double kBoronCoreThickness = kLayer3Thickness - 2.0 * kBoronSheetThickness;

    constexpr G4double kSiPMHalfX = 1.6 * mm;
    constexpr G4double kSiPMHalfY = 5.0 * mm;
    constexpr G4double kSiPMHalfZ = 5.0 * mm;
    constexpr G4double kSiPMGap = 1.2 * mm;

    constexpr G4double kScintPhotonsPerKeV = 50.0;
    constexpr G4double kOpticalCollectionFactor = 0.08;
    constexpr G4double kB10MassFraction = 0.05;
    constexpr G4double kB10CoreMassFraction = 0.20;

    constexpr G4double kWorldHalfSize = 1.0 * m;

    bool IsEMResolutionBeam()
    {
        const std::string beam = kBeamParticleName;
        return (beam == "e-" || beam == "e+");
    }

    G4double BeamEnergyGeV()
    {
        return kBeamEnergy / GeV;
    }

    G4double TargetEMResolutionPercent()
    {
        const G4double eGeV = BeamEnergyGeV();
        return (eGeV > 0.0) ? (kTargetStochasticTermPercent / std::sqrt(eGeV))
            : std::numeric_limits<G4double>::quiet_NaN();
    }

    G4double UniformReferenceEMResolutionPercent()
    {
        const G4double eGeV = BeamEnergyGeV();
        return (eGeV > 0.0) ? (kUniformReferenceStochasticTermPercent / std::sqrt(eGeV))
            : std::numeric_limits<G4double>::quiet_NaN();
    }

    G4double RelativeImprovementPercent(const G4double measured,
        const G4double reference)
    {
        if (!std::isfinite(measured) || !std::isfinite(reference) || reference <= 0.0)
        {
            return std::numeric_limits<G4double>::quiet_NaN();
        }
        return 100.0 * (reference - measured) / reference;
    }

    G4double Lerp(const G4double a, const G4double b, const G4double t)
    {
        return a + (b - a) * t;
    }

    bool IsLayer3VolumeName(const G4String& name)
    {
        return (name == "BoronSheet1" || name == "BoronCore" || name == "BoronSheet2");
    }

    bool IsActiveVolumeName(const G4String& name)
    {
        return (name == "EM" || name.find("HadScint_") == 0 || IsLayer3VolumeName(name));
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

        DepthSlice slice;
        slice.x1 = Lerp(halfXFront, halfXBack, t1);
        slice.x2 = Lerp(halfXFront, halfXBack, t2);
        slice.y1 = Lerp(halfYFront, halfYBack, t1);
        slice.y2 = Lerp(halfYFront, halfYBack, t2);
        slice.zCenter = 0.5 * (zFront + zBack);
        slice.halfZ = 0.5 * (zBack - zFront);
        return slice;
    }
}

class CaloSD : public G4VSensitiveDetector
{
public:
    explicit CaloSD(const G4String& name)
        : G4VSensitiveDetector(name)
    {
    }

    G4bool ProcessHits(G4Step* step, G4TouchableHistory*) override
    {
        return (step != nullptr);
    }
};

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    G4LogicalVolume* logicWorld = nullptr;
    G4LogicalVolume* logicEM = nullptr;
    std::vector<G4LogicalVolume*> logicHadScint;
    G4LogicalVolume* logicBoronSheet1 = nullptr;
    G4LogicalVolume* logicBoronCore = nullptr;
    G4LogicalVolume* logicBoronSheet2 = nullptr;

    static G4double GetLayer3AreaCm2()
    {
        return (2.0 * kBackHalfX / cm) * (2.0 * kBackHalfY / cm);
    }

    G4VPhysicalVolume* Construct() override
    {
        auto* nist = G4NistManager::Instance();
        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* pbwo4 = nist->FindOrBuildMaterial("G4_PbWO4");
        auto* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
        auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
        auto* silicon = nist->FindOrBuildMaterial("G4_Si");

        auto* isoB10 = new G4Isotope("B10", 5, 10, 10.012937 * g / mole);
        auto* elB10 = new G4Element("Boron10", "B", 1);
        elB10->AddIsotope(isoB10, 100.0 * perCent);

        auto* b10Scint = new G4Material("B10LoadedScint", 1.05 * g / cm3, 2);
        b10Scint->AddMaterial(scint, 1.0 - kB10MassFraction);
        b10Scint->AddElement(elB10, kB10MassFraction);

        auto* b10Core = new G4Material("B10Core", 1.10 * g / cm3, 2);
        b10Core->AddMaterial(scint, 1.0 - kB10CoreMassFraction);
        b10Core->AddElement(elB10, kB10CoreMassFraction);

        auto* solidWorld = new G4Box("World", kWorldHalfSize, kWorldHalfSize, kWorldHalfSize);
        logicWorld = new G4LogicalVolume(solidWorld, air, "World");
        auto* physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld, "World", nullptr, false, 0);

        const G4double emFrontZ = -0.5 * (kEMThickness + kHadThickness + kLayer3Thickness);
        const G4double emBackZ = emFrontZ + kEMThickness;
        const G4double hadFrontZ = emBackZ;
        const G4double hadBackZ = hadFrontZ + kHadThickness;
        const G4double layer3FrontZ = hadBackZ;
        const G4double layer3BackZ = layer3FrontZ + kLayer3Thickness;
        const G4double zShift = -0.5 * (emFrontZ + layer3BackZ);

        auto placeSiPM = [&](const G4String& name,
            const G4double centerX,
            const G4double centerY,
            const G4double centerZ,
            const G4double halfY,
            const G4double halfZ,
            const G4int copyNo)
            {
                auto* solid = new G4Box(name, kSiPMHalfX, halfY, halfZ);
                auto* logic = new G4LogicalVolume(solid, silicon, name + "_LV");
                new G4PVPlacement(nullptr,
                    G4ThreeVector(centerX, centerY, centerZ),
                    logic,
                    name,
                    logicWorld,
                    false,
                    copyNo);

                auto* vis = new G4VisAttributes(G4Colour(0.06, 0.08, 0.12, 1.0));
                vis->SetForceSolid(true);
                logic->SetVisAttributes(vis);
            };

        auto* solidEM = new G4Trd("EM",
            kFrontHalfX, kMidHalfX,
            kFrontHalfY, kMidHalfY,
            0.5 * kEMThickness);
        logicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (emFrontZ + emBackZ) + zShift),
            logicEM,
            "EM",
            logicWorld,
            false,
            0);

        placeSiPM("EM_SiPM",
            kMidHalfX + kSiPMGap + kSiPMHalfX,
            0.0,
            0.5 * (emFrontZ + emBackZ) + zShift,
            0.9 * cm,
            1.0 * cm,
            0);

        logicHadScint.clear();
        logicHadScint.reserve(kHadCells);

        for (G4int i = 0; i < kHadCells; ++i)
        {
            const G4double cellFront = hadFrontZ + i * kHadCellThickness;
            const G4double absFront = cellFront;
            const G4double absBack = absFront + kSteelThickness;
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

            const std::string absName = "HadAbs_Steel_" + std::to_string(i);
            auto* solidAbs = new G4Trd(absName.c_str(),
                absSlice.x1, absSlice.x2,
                absSlice.y1, absSlice.y2,
                absSlice.halfZ);
            auto* logicAbs = new G4LogicalVolume(solidAbs, steel, absName.c_str());
            new G4PVPlacement(nullptr,
                G4ThreeVector(0.0, 0.0, absSlice.zCenter + zShift),
                logicAbs,
                absName.c_str(),
                logicWorld,
                false,
                i);

            const std::string sciName = "HadScint_" + std::to_string(i);
            auto* solidSci = new G4Trd(sciName.c_str(),
                sciSlice.x1, sciSlice.x2,
                sciSlice.y1, sciSlice.y2,
                sciSlice.halfZ);
            auto* logicSci = new G4LogicalVolume(solidSci, scint, sciName.c_str());
            new G4PVPlacement(nullptr,
                G4ThreeVector(0.0, 0.0, sciSlice.zCenter + zShift),
                logicSci,
                sciName.c_str(),
                logicWorld,
                false,
                i);
            logicHadScint.push_back(logicSci);

            const G4double sipmX = ((sciSlice.x1 > sciSlice.x2) ? sciSlice.x1 : sciSlice.x2) + kSiPMGap + kSiPMHalfX;
            placeSiPM("HadSiPM_" + std::to_string(i),
                sipmX,
                0.0,
                sciSlice.zCenter + zShift,
                0.5 * cm,
                0.5 * cm,
                i);

            auto* absVis = new G4VisAttributes(G4Colour(0.63, 0.66, 0.70, 1.0));
            absVis->SetForceSolid(true);
            absVis->SetForceAuxEdgeVisible(true);
            logicAbs->SetVisAttributes(absVis);
        }

        const G4double b1Front = layer3FrontZ;
        const G4double b1Back = b1Front + kBoronSheetThickness;
        const G4double coreFront = b1Back;
        const G4double coreBack = coreFront + kBoronCoreThickness;
        const G4double b2Front = coreBack;
        const G4double b2Back = layer3BackZ;

        auto* solidB1 = new G4Box("BoronSheet1", kBackHalfX, kBackHalfY, 0.5 * kBoronSheetThickness);
        logicBoronSheet1 = new G4LogicalVolume(solidB1, b10Scint, "BoronSheet1");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (b1Front + b1Back) + zShift),
            logicBoronSheet1,
            "BoronSheet1",
            logicWorld,
            false,
            0);

        auto* solidCore = new G4Box("BoronCore", kBackHalfX, kBackHalfY, 0.5 * kBoronCoreThickness);
        logicBoronCore = new G4LogicalVolume(solidCore, b10Core, "BoronCore");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (coreFront + coreBack) + zShift),
            logicBoronCore,
            "BoronCore",
            logicWorld,
            false,
            0);

        auto* solidB2 = new G4Box("BoronSheet2", kBackHalfX, kBackHalfY, 0.5 * kBoronSheetThickness);
        logicBoronSheet2 = new G4LogicalVolume(solidB2, b10Scint, "BoronSheet2");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (b2Front + b2Back) + zShift),
            logicBoronSheet2,
            "BoronSheet2",
            logicWorld,
            false,
            0);

        const G4double layer3SiPMX = kBackHalfX + kSiPMGap + kSiPMHalfX;
        placeSiPM("Layer3_SiPM_B1",
            layer3SiPMX,
            +2.0 * cm,
            0.5 * (b1Front + b1Back) + zShift,
            0.5 * cm,
            0.5 * cm,
            0);
        placeSiPM("Layer3_SiPM_B2",
            layer3SiPMX,
            -2.0 * cm,
            0.5 * (b2Front + b2Back) + zShift,
            0.5 * cm,
            0.5 * cm,
            1);

        logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

        auto* emVis = new G4VisAttributes(G4Colour(0.96, 0.72, 0.16, 0.90));
        emVis->SetForceSolid(true);
        emVis->SetForceAuxEdgeVisible(true);
        logicEM->SetVisAttributes(emVis);

        auto* hadScintVis = new G4VisAttributes(G4Colour(0.05, 0.88, 0.36, 0.75));
        hadScintVis->SetForceSolid(true);
        hadScintVis->SetForceAuxEdgeVisible(true);
        for (std::size_t i = 0; i < logicHadScint.size(); ++i)
        {
            logicHadScint[i]->SetVisAttributes(hadScintVis);
        }

        auto* bSheetVis = new G4VisAttributes(G4Colour(0.12, 0.48, 0.98, 0.90));
        bSheetVis->SetForceSolid(true);
        logicBoronSheet1->SetVisAttributes(bSheetVis);
        logicBoronSheet2->SetVisAttributes(bSheetVis);

        auto* bCoreVis = new G4VisAttributes(G4Colour(0.55, 0.15, 0.80, 0.55));
        bCoreVis->SetForceSolid(true);
        bCoreVis->SetForceAuxEdgeVisible(true);
        logicBoronCore->SetVisAttributes(bCoreVis);

        return physWorld;
    }

    void ConstructSDandField() override
    {
        auto* sdManager = G4SDManager::GetSDMpointer();
        auto* caloSD = new CaloSD("CalorimeterSD");
        sdManager->AddNewDetector(caloSD);

        SetSensitiveDetector(logicEM, caloSD);
        for (std::size_t i = 0; i < logicHadScint.size(); ++i)
        {
            SetSensitiveDetector(logicHadScint[i], caloSD);
        }
        SetSensitiveDetector(logicBoronSheet1, caloSD);
        SetSensitiveDetector(logicBoronCore, caloSD);
        SetSensitiveDetector(logicBoronSheet2, caloSD);
    }
};

class EventAction : public G4UserEventAction
{
public:
    EventAction()
    {
        outFile.open(kCsvFileName, std::ios::out);
        outFile << std::fixed << std::setprecision(6);
        WriteHeader();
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
        currentEventID = (event != nullptr) ? event->GetEventID() : -1;

        edepEMMeV = 0.0;
        edepHadEarlyMeV = 0.0;
        edepHadMidMeV = 0.0;
        edepHadLateMeV = 0.0;
        edepBoronSheet1MeV = 0.0;
        edepBoronCoreMeV = 0.0;
        edepBoronSheet2MeV = 0.0;

        layer3EntryCount = 0;
        layer3TrackIDs.clear();
        boronCoreCaptureCount = 0;
        boronSheet1CaptureCount = 0;
        boronSheet2CaptureCount = 0;
    }

    void EndOfEventAction(const G4Event*) override
    {
        const G4double edepHadTotal = edepHadEarlyMeV + edepHadMidMeV + edepHadLateMeV;
        const G4double edepLayer3 = edepBoronSheet1MeV + edepBoronCoreMeV + edepBoronSheet2MeV;
        const G4double totalVisibleE = edepEMMeV + edepHadTotal + edepLayer3;
        const G4double eOverH = (edepHadTotal > 0.0) ? (edepEMMeV / edepHadTotal) : 0.0;
        const G4double eventResponse = (kBeamEnergy / MeV > 0.0) ? (totalVisibleE / (kBeamEnergy / MeV)) : 0.0;
        const G4double eventBiasMeV = totalVisibleE - (kBeamEnergy / MeV);

        const G4double estimatedEntriesPerSpill = static_cast<G4double>(layer3EntryCount) * kParticlesPerSpill;
        const G4double neutronFlux =
            (DetectorConstruction::GetLayer3AreaCm2() > 0.0 && (kSpillDuration / s) > 0.0)
            ? estimatedEntriesPerSpill / (DetectorConstruction::GetLayer3AreaCm2() * (kSpillDuration / s))
            : 0.0;

        const G4double boronSheet1Photons = edepBoronSheet1MeV * 1000.0 * kScintPhotonsPerKeV * kOpticalCollectionFactor;
        const G4double boronSheet2Photons = edepBoronSheet2MeV * 1000.0 * kScintPhotonsPerKeV * kOpticalCollectionFactor;
        const G4double boronCoreProxy = edepBoronCoreMeV;

        ++eventCount;

        ++totalResolutionEventCount;
        const G4double deltaTotal = totalVisibleE - runningMeanTotalRecoMeV;
        runningMeanTotalRecoMeV += deltaTotal / totalResolutionEventCount;
        const G4double deltaTotal2 = totalVisibleE - runningMeanTotalRecoMeV;
        runningM2TotalReco += deltaTotal * deltaTotal2;

        if (IsEMResolutionBeam())
        {
            ++emResolutionEventCount;
            const G4double deltaEM = edepEMMeV - runningMeanEMRecoMeV;
            runningMeanEMRecoMeV += deltaEM / emResolutionEventCount;
            const G4double deltaEM2 = edepEMMeV - runningMeanEMRecoMeV;
            runningM2EMReco += deltaEM * deltaEM2;
        }

        sumFlux += neutronFlux;
        totalCaptures += (boronCoreCaptureCount + boronSheet1CaptureCount + boronSheet2CaptureCount);

        WriteRow("EVENT",
            currentEventID,
            edepEMMeV,
            edepHadEarlyMeV,
            edepHadMidMeV,
            edepHadLateMeV,
            edepHadTotal,
            edepBoronSheet1MeV,
            edepBoronCoreMeV,
            edepBoronSheet2MeV,
            edepLayer3,
            totalVisibleE,
            eventResponse,
            eventBiasMeV,
            eOverH,
            layer3EntryCount,
            static_cast<G4int>(layer3TrackIDs.size()),
            estimatedEntriesPerSpill,
            neutronFlux,
            boronCoreCaptureCount,
            boronSheet1CaptureCount,
            boronSheet2CaptureCount,
            boronCoreCaptureCount + boronSheet1CaptureCount + boronSheet2CaptureCount,
            boronSheet1Photons,
            boronSheet2Photons,
            boronCoreProxy);
    }

    void WriteRunSummary()
    {
        const G4double meanFlux = (eventCount > 0) ? (sumFlux / eventCount) : 0.0;

        WriteRow("RUN_SUMMARY",
            -1,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0,
            0,
            0.0,
            meanFlux,
            0,
            0,
            0,
            totalCaptures,
            0.0,
            0.0,
            0.0);
    }

    void AccumulateVisibleDeposit(const G4String& volumeName, const G4double edepMeV)
    {
        if (edepMeV <= 0.0)
        {
            return;
        }

        if (volumeName == "EM")
        {
            edepEMMeV += edepMeV;
        }
        else if (volumeName.find("HadScint_") == 0)
        {
            const int idx = std::stoi(std::string(volumeName).substr(9));
            if (idx < 3)
            {
                edepHadEarlyMeV += edepMeV;
            }
            else if (idx < 6)
            {
                edepHadMidMeV += edepMeV;
            }
            else
            {
                edepHadLateMeV += edepMeV;
            }
        }
        else if (volumeName == "BoronSheet1")
        {
            edepBoronSheet1MeV += edepMeV;
        }
        else if (volumeName == "BoronCore")
        {
            edepBoronCoreMeV += edepMeV;
        }
        else if (volumeName == "BoronSheet2")
        {
            edepBoronSheet2MeV += edepMeV;
        }
    }

    void RecordLayer3Entry(const G4int trackID)
    {
        ++layer3EntryCount;
        layer3TrackIDs.insert(trackID);
    }

    void RecordCapture(const G4String& volumeName)
    {
        if (volumeName == "BoronCore")
        {
            ++boronCoreCaptureCount;
        }
        else if (volumeName == "BoronSheet1")
        {
            ++boronSheet1CaptureCount;
        }
        else if (volumeName == "BoronSheet2")
        {
            ++boronSheet2CaptureCount;
        }
    }

private:
    void WriteHeader()
    {
        outFile
            << "row_type,event_id,beam_particle,beam_energy_MeV,beam_energy_GeV,particles_per_spill,spill_duration_s,layer3_area_cm2,"
            << "edep_em_MeV,edep_had_early_MeV,edep_had_mid_MeV,edep_had_late_MeV,edep_had_total_MeV,"
            << "edep_boron_sheet1_MeV,edep_boron_core_MeV,edep_boron_sheet2_MeV,edep_layer3_total_MeV,"
            << "total_visible_reco_MeV,total_visible_response_Erec_over_Ebeam,total_visible_bias_MeV,e_over_h_proxy,"
            << "layer3_neutron_entries_per_event,layer3_unique_neutron_tracks_per_event,layer3_neutron_entries_estimated_per_spill,neutron_flux_n_per_cm2_per_s,"
            << "boron_core_captures_per_event,boron_sheet1_captures_per_event,boron_sheet2_captures_per_event,total_captures_per_event,"
            << "boron_sheet1_sipm_photons,boron_sheet2_sipm_photons,boron_core_proxy_MeV,"
            << "running_total_mean_reco_MeV,running_total_sigma_MeV,running_total_resolution_percent,"
            << "em_resolution_mode_active,running_em_mean_MeV,running_em_sigma_MeV,measured_em_resolution_percent,target_em_resolution_percent,uniform_reference_em_resolution_percent,absolute_improvement_percent_points_vs_uniform,relative_improvement_percent_vs_uniform";
    }

    G4double TotalSigmaMeV() const
    {
        if (totalResolutionEventCount < 2)
        {
            return 0.0;
        }
        const G4double variance = runningM2TotalReco / totalResolutionEventCount;
        return (variance > 0.0) ? std::sqrt(variance) : 0.0;
    }

    G4double TotalResolutionPercent() const
    {
        return (runningMeanTotalRecoMeV > 0.0) ? 100.0 * TotalSigmaMeV() / runningMeanTotalRecoMeV : 0.0;
    }

    G4double EMSigmaMeV() const
    {
        if (emResolutionEventCount < 2)
        {
            return 0.0;
        }
        const G4double variance = runningM2EMReco / emResolutionEventCount;
        return (variance > 0.0) ? std::sqrt(variance) : 0.0;
    }

    G4double EMResolutionPercent() const
    {
        if (!IsEMResolutionBeam() || runningMeanEMRecoMeV <= 0.0)
        {
            return std::numeric_limits<G4double>::quiet_NaN();
        }
        return 100.0 * EMSigmaMeV() / runningMeanEMRecoMeV;
    }

    void WriteRow(const char* rowType,
        const G4int eventID,
        const G4double edepEM,
        const G4double edepHadEarly,
        const G4double edepHadMid,
        const G4double edepHadLate,
        const G4double edepHadTotal,
        const G4double edepBoronSheet1,
        const G4double edepBoronCore,
        const G4double edepBoronSheet2,
        const G4double edepLayer3,
        const G4double totalVisibleReco,
        const G4double totalVisibleResponse,
        const G4double totalVisibleBias,
        const G4double eOverH,
        const G4int layer3Entries,
        const G4int uniqueLayer3Tracks,
        const G4double estimatedEntriesPerSpill,
        const G4double neutronFlux,
        const G4int boronCoreCaptures,
        const G4int boronSheet1Captures,
        const G4int boronSheet2Captures,
        const G4int totalEventCaptures,
        const G4double boronSheet1Photons,
        const G4double boronSheet2Photons,
        const G4double boronCoreProxy)
    {
        const G4double measuredEMRes = EMResolutionPercent();
        const G4double targetEMRes = IsEMResolutionBeam() ? TargetEMResolutionPercent()
            : std::numeric_limits<G4double>::quiet_NaN();
        const G4double uniformEMRes = IsEMResolutionBeam() ? UniformReferenceEMResolutionPercent()
            : std::numeric_limits<G4double>::quiet_NaN();
        const G4double absImprovement = (std::isfinite(measuredEMRes) && std::isfinite(uniformEMRes))
            ? (uniformEMRes - measuredEMRes)
            : std::numeric_limits<G4double>::quiet_NaN();
        const G4double relImprovement = RelativeImprovementPercent(measuredEMRes, uniformEMRes);

        outFile
            << rowType << ','
            << eventID << ','
            << kBeamParticleName << ','
            << (kBeamEnergy / MeV) << ','
            << BeamEnergyGeV() << ','
            << kParticlesPerSpill << ','
            << (kSpillDuration / s) << ','
            << DetectorConstruction::GetLayer3AreaCm2() << ','
            << edepEM << ','
            << edepHadEarly << ','
            << edepHadMid << ','
            << edepHadLate << ','
            << edepHadTotal << ','
            << edepBoronSheet1 << ','
            << edepBoronCore << ','
            << edepBoronSheet2 << ','
            << edepLayer3 << ','
            << totalVisibleReco << ','
            << totalVisibleResponse << ','
            << totalVisibleBias << ','
            << eOverH << ','
            << layer3Entries << ','
            << uniqueLayer3Tracks << ','
            << estimatedEntriesPerSpill << ','
            << neutronFlux << ','
            << boronCoreCaptures << ','
            << boronSheet1Captures << ','
            << boronSheet2Captures << ','
            << totalEventCaptures << ','
            << boronSheet1Photons << ','
            << boronSheet2Photons << ','
            << boronCoreProxy << ','
            << runningMeanTotalRecoMeV << ','
            << TotalSigmaMeV() << ','
            << TotalResolutionPercent() << ','
            << (IsEMResolutionBeam() ? 1 : 0) << ','
            << (IsEMResolutionBeam() ? runningMeanEMRecoMeV : std::numeric_limits<G4double>::quiet_NaN()) << ','
            << (IsEMResolutionBeam() ? EMSigmaMeV() : std::numeric_limits<G4double>::quiet_NaN()) << ','
            << measuredEMRes << ','
            << targetEMRes << ','
            << uniformEMRes << ','
            << absImprovement << ','
            << relImprovement << ',';
    }

private:
    std::ofstream outFile;
    G4int currentEventID = -1;
    G4int eventCount = 0;

    G4double edepEMMeV = 0.0;
    G4double edepHadEarlyMeV = 0.0;
    G4double edepHadMidMeV = 0.0;
    G4double edepHadLateMeV = 0.0;
    G4double edepBoronSheet1MeV = 0.0;
    G4double edepBoronCoreMeV = 0.0;
    G4double edepBoronSheet2MeV = 0.0;

    G4int layer3EntryCount = 0;
    std::set<G4int> layer3TrackIDs;
    G4int boronCoreCaptureCount = 0;
    G4int boronSheet1CaptureCount = 0;
    G4int boronSheet2CaptureCount = 0;

    G4int totalResolutionEventCount = 0;
    G4double runningMeanTotalRecoMeV = 0.0;
    G4double runningM2TotalReco = 0.0;

    G4int emResolutionEventCount = 0;
    G4double runningMeanEMRecoMeV = 0.0;
    G4double runningM2EMReco = 0.0;

    G4double sumFlux = 0.0;
    G4int totalCaptures = 0;
};

class RunAction : public G4UserRunAction
{
public:
    explicit RunAction(EventAction* eventAction)
        : fEventAction(eventAction)
    {
    }

    void EndOfRunAction(const G4Run*) override
    {
        if (fEventAction != nullptr)
        {
            fEventAction->WriteRunSummary();
        }
    }

private:
    EventAction* fEventAction = nullptr;
};

class PrimaryGenerator : public G4VUserPrimaryGeneratorAction
{
public:
    PrimaryGenerator()
    {
        gun = new G4ParticleGun(1);
        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(kBeamParticleName);
        if (particle == nullptr)
        {
            G4Exception("PrimaryGenerator::PrimaryGenerator()",
                "Beam001",
                FatalException,
                "Requested beam particle was not found.");
        }

        gun->SetParticleDefinition(particle);
        gun->SetParticleEnergy(kBeamEnergy);
        gun->SetParticlePosition(G4ThreeVector(0.0, 0.0, -45.0 * cm));
        gun->SetParticleMomentumDirection(G4ThreeVector(0.0, 0.0, 1.0));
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
    explicit SteppingAction(EventAction* eventAction)
        : fEventAction(eventAction)
    {
    }

    void UserSteppingAction(const G4Step* step) override
    {
        if (step == nullptr || fEventAction == nullptr)
        {
            return;
        }

        const auto* track = step->GetTrack();
        const auto* pre = step->GetPreStepPoint();
        const auto* post = step->GetPostStepPoint();
        if (track == nullptr || pre == nullptr || post == nullptr)
        {
            return;
        }

        const auto* particle = track->GetParticleDefinition();
        const bool isNeutron = (particle != nullptr && particle->GetParticleName() == "neutron");
        const auto* preVol = pre->GetPhysicalVolume();
        const auto* postVol = post->GetPhysicalVolume();
        const G4double edepMeV = step->GetTotalEnergyDeposit() / MeV;

        if (preVol != nullptr && IsActiveVolumeName(preVol->GetName()))
        {
            fEventAction->AccumulateVisibleDeposit(preVol->GetName(), edepMeV);
        }

        const bool enteredLayer3 =
            isNeutron &&
            postVol != nullptr && IsLayer3VolumeName(postVol->GetName()) &&
            post->GetStepStatus() == fGeomBoundary &&
            !(preVol != nullptr && IsLayer3VolumeName(preVol->GetName()));
        if (enteredLayer3)
        {
            fEventAction->RecordLayer3Entry(track->GetTrackID());
        }

        const auto* proc = post->GetProcessDefinedStep();
        const bool isCapture = (isNeutron && proc != nullptr && proc->GetProcessName() == "nCapture");
        if (isCapture && preVol != nullptr && IsLayer3VolumeName(preVol->GetName()))
        {
            fEventAction->RecordCapture(preVol->GetName());
        }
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
        SetUserAction(new RunAction(eventAction));
        SetUserAction(new SteppingAction(eventAction));
    }
};

int main(int argc, char** argv)
{
    auto* runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
    runManager->SetUserInitialization(new DetectorConstruction());
    runManager->SetUserInitialization(new QBBC());
    runManager->SetUserInitialization(new ActionInitialization());
    runManager->Initialize();

    auto* uiManager = G4UImanager::GetUIpointer();

    if (argc > 1)
    {
        G4String command = "/control/execute ";
        uiManager->ApplyCommand(command + G4String(argv[1]));
    }
    else
    {
        auto* visManager = new G4VisExecutive();
        visManager->Initialize();

        auto* ui = new G4UIExecutive(argc, argv);
        uiManager->ApplyCommand("/vis/open OGL");
        uiManager->ApplyCommand("/vis/viewer/set/style surface");
        uiManager->ApplyCommand("/vis/drawVolume");
        uiManager->ApplyCommand("/vis/viewer/set/hiddenEdge 1");
        uiManager->ApplyCommand("/vis/scene/add/axes 0 0 0 20 cm");
        uiManager->ApplyCommand("/tracking/storeTrajectory 1");
        uiManager->ApplyCommand("/vis/scene/add/trajectories smooth");
        uiManager->ApplyCommand("/vis/viewer/set/viewpointThetaPhi 70 25");
        uiManager->ApplyCommand("/vis/viewer/zoom 1.4");
        uiManager->ApplyCommand("/vis/viewer/refresh");

        ui->SessionStart();

        delete ui;
        delete visManager;
    }

    delete runManager;
    return 0;
}
