#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"

#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Trd.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"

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
#include "G4Exception.hh"

#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include "FTFP_BERT_HP.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "Randomize.hh"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <string>
#include <vector>

namespace Proposal
{
    // e- 100-500 MeV: EM cal | pi- 1-3 GeV: hadronic | proton 2 GeV: neutron | mu-: MIP
    constexpr const char* kBeamParticleName = "proton";
    constexpr G4double    kBeamEnergy = 2 * GeV;

    constexpr G4double kParticlesPerSpill = 1.0e6;
    constexpr G4double kSpillDuration = 0.4 * s;

    constexpr const char* kCsvFileName = "graded_calorimeter_proposal.csv";

    constexpr G4double kTargetStochasticTermPercent = 12.0;
    constexpr G4double kUniformReferenceStochasticTermPercent = 13.64;

    constexpr G4double kProposalNeutronFluxMin = 1.0e6; // n / cm^2
    constexpr G4double kProposalNeutronFluxMax = 1.0e8; // n / cm^2

    // 6 cm = ~6.6 X0
    constexpr G4double kFrontHalfX = 2.5 * cm; // 5 cm front face
    constexpr G4double kFrontHalfY = 2.5 * cm;
    constexpr G4double kMidHalfX = 3.5 * cm; // 7 cm mid detector
    constexpr G4double kMidHalfY = 3.5 * cm;
    constexpr G4double kBackHalfX = 5.0 * cm; // 10 cm back face
    constexpr G4double kBackHalfY = 5.0 * cm;

    constexpr G4double kEMThickness = 6.0 * cm;

    constexpr G4int    kHadCells = 10;
    constexpr G4double kSteelThickness = 1.5 * cm;
    constexpr G4double kHadScintThickness = 0.5 * cm;
    constexpr G4double kHadThickness = kHadCells * (kSteelThickness + kHadScintThickness);

    // Layer 3: B10(1mm) + Li6F + B10(1mm)
    constexpr G4double kLayer3Thickness = 2.0 * cm;
    constexpr G4double kB10SheetThickness = 1.0 * mm;
    constexpr G4double kLi6Thickness = kLayer3Thickness - 2.0 * kB10SheetThickness;

    constexpr G4double kScintPhotonsPerKeV = 50.0;
    constexpr G4double kOpticalCollectionFactor = 0.08;
    constexpr G4double kB10MassFraction = 0.05;

    // EM readout — only active when beam is e-/e+
    constexpr G4bool   kUseEMOption4ForElectronMode = true;
    constexpr G4double kPbwo4DetectedPEPerMeV = 4.5;   // effective detected photoelectrons / MeV
    constexpr G4double kEMElectronicNoiseMeV = 0.0;   // keep zero unless you want explicit readout noise

    constexpr G4double kWorldHalfSize = 1.0 * m;
    constexpr G4double kDetectorDepth = kEMThickness + kHadThickness + kLayer3Thickness;

    G4double BeamEnergyGeV()
    {
        return kBeamEnergy / GeV;
    }

    G4double SafeNaN()
    {
        return std::numeric_limits<G4double>::quiet_NaN();
    }

    bool IsElectronBeam()
    {
        const std::string beam = kBeamParticleName;
        return (beam == "e-" || beam == "e+");
    }

    G4double TargetEMResolutionPercent()
    {
        const G4double eGeV = BeamEnergyGeV();
        return (eGeV > 0.0) ? (kTargetStochasticTermPercent / std::sqrt(eGeV)) : SafeNaN();
    }

    G4double UniformReferenceEMResolutionPercent()
    {
        const G4double eGeV = BeamEnergyGeV();
        return (eGeV > 0.0) ? (kUniformReferenceStochasticTermPercent / std::sqrt(eGeV)) : SafeNaN();
    }

    G4double RelativeImprovementPercent(const G4double measured, const G4double reference)
    {
        if (!std::isfinite(measured) || !std::isfinite(reference) || reference <= 0.0)
        {
            return SafeNaN();
        }
        return 100.0 * (reference - measured) / reference;
    }

    G4double Lerp(const G4double a, const G4double b, const G4double t)
    {
        return a + (b - a) * t;
    }

    bool IsLayer3VolumeName(const G4String& name)
    {
        return (name == "B10Sheet1" || name == "Li6Converter" || name == "B10Sheet2");
    }

    bool IsActiveVolumeName(const G4String& name)
    {
        return (name == "EM" || name.find("HadScint_") == 0 || IsLayer3VolumeName(name));
    }

    G4int HadScintIndexFromName(const G4String& name)
    {
        if (name.find("HadScint_") != 0)
        {
            return -1;
        }
        return std::stoi(std::string(name).substr(9));
    }

    struct DepthSlice
    {
        G4double x1 = 0.0;
        G4double x2 = 0.0;
        G4double y1 = 0.0;
        G4double y2 = 0.0;
        G4double zCenter = 0.0;
        G4double halfZ = 0.0;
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
    G4LogicalVolume* fLogicWorld = nullptr;
    G4LogicalVolume* fLogicEM = nullptr;
    std::vector<G4LogicalVolume*> fLogicHadScint;
    G4LogicalVolume* fLogicB10Sheet1 = nullptr;
    G4LogicalVolume* fLogicLi6 = nullptr;
    G4LogicalVolume* fLogicB10Sheet2 = nullptr;

    static G4double GetLayer3AreaCm2()
    {
        return (2.0 * Proposal::kBackHalfX / cm) * (2.0 * Proposal::kBackHalfY / cm);
    }

    static G4double GetDetectorDepthCm()
    {
        return Proposal::kDetectorDepth / cm;
    }

    G4VPhysicalVolume* Construct() override
    {
        auto* nist = G4NistManager::Instance();

        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* pbwo4 = nist->FindOrBuildMaterial("G4_PbWO4");
        auto* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
        if (!steel)
        {
            steel = nist->FindOrBuildMaterial("G4_Fe");
        }
        auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

        // Li-6 enriched converter.
        auto* isoLi6 = new G4Isotope("Li6", 3, 6, 6.015122795 * g / mole);
        auto* isoF19 = new G4Isotope("F19", 9, 19, 18.998403163 * g / mole);

        auto* elLi6 = new G4Element("Lithium6", "Li", 1);
        auto* elF = new G4Element("Fluorine", "F", 1);

        elLi6->AddIsotope(isoLi6, 100.0 * perCent);
        elF->AddIsotope(isoF19, 100.0 * perCent);

        auto* li6f = new G4Material("Li6F", 2.54 * g / cm3, 2);
        li6f->AddElement(elLi6, 1);
        li6f->AddElement(elF, 1);

        // Boron-loaded scintillator.
        auto* isoB10 = new G4Isotope("B10", 5, 10, 10.012937 * g / mole);
        auto* elB10 = new G4Element("Boron10", "B", 1);
        elB10->AddIsotope(isoB10, 100.0 * perCent);

        auto* b10Scint = new G4Material("B10LoadedScint", 1.05 * g / cm3, 2);
        b10Scint->AddMaterial(scint, 1.0 - Proposal::kB10MassFraction);
        b10Scint->AddElement(elB10, Proposal::kB10MassFraction);

        // World.
        auto* solidWorld = new G4Box("World",
            Proposal::kWorldHalfSize,
            Proposal::kWorldHalfSize,
            Proposal::kWorldHalfSize);
        fLogicWorld = new G4LogicalVolume(solidWorld, air, "World");
        auto* physWorld = new G4PVPlacement(nullptr,
            G4ThreeVector(),
            fLogicWorld,
            "World",
            nullptr,
            false,
            0,
            true);

        const G4double detectorFrontZ = -0.5 * Proposal::kDetectorDepth;

        const G4double emFrontZ = detectorFrontZ;
        const G4double emBackZ = emFrontZ + Proposal::kEMThickness;
        const G4double hadFrontZ = emBackZ;
        const G4double hadBackZ = hadFrontZ + Proposal::kHadThickness;
        const G4double layer3FrontZ = hadBackZ;
        const G4double layer3BackZ = layer3FrontZ + Proposal::kLayer3Thickness;

        // Layer 1
        auto* solidEM = new G4Trd("EM",
            Proposal::kFrontHalfX, Proposal::kMidHalfX,
            Proposal::kFrontHalfY, Proposal::kMidHalfY,
            0.5 * Proposal::kEMThickness);
        fLogicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");

        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (emFrontZ + emBackZ)),
            fLogicEM,
            "EM",
            fLogicWorld,
            false,
            0,
            true);

        // Layer 2
        fLogicHadScint.clear();
        fLogicHadScint.reserve(Proposal::kHadCells);

        for (G4int i = 0; i < Proposal::kHadCells; ++i)
        {
            const G4double cellFront = hadFrontZ + i * (Proposal::kSteelThickness + Proposal::kHadScintThickness);

            const G4double steelFront = cellFront;
            const G4double steelBack = steelFront + Proposal::kSteelThickness;
            const G4double scintFront = steelBack;
            const G4double scintBack = scintFront + Proposal::kHadScintThickness;

            const auto steelSlice = Proposal::MakeSlice(steelFront, steelBack,
                hadFrontZ, hadBackZ,
                Proposal::kMidHalfX, Proposal::kBackHalfX,
                Proposal::kMidHalfY, Proposal::kBackHalfY);

            const auto scintSlice = Proposal::MakeSlice(scintFront, scintBack,
                hadFrontZ, hadBackZ,
                Proposal::kMidHalfX, Proposal::kBackHalfX,
                Proposal::kMidHalfY, Proposal::kBackHalfY);

            const std::string steelName = "HadSteel_" + std::to_string(i);
            auto* solidSteel = new G4Trd(steelName.c_str(),
                steelSlice.x1, steelSlice.x2,
                steelSlice.y1, steelSlice.y2,
                steelSlice.halfZ);
            auto* logicSteel = new G4LogicalVolume(solidSteel, steel, steelName.c_str());

            new G4PVPlacement(nullptr,
                G4ThreeVector(0.0, 0.0, steelSlice.zCenter),
                logicSteel,
                steelName.c_str(),
                fLogicWorld,
                false,
                i,
                true);

            const std::string scintName = "HadScint_" + std::to_string(i);
            auto* solidScint = new G4Trd(scintName.c_str(),
                scintSlice.x1, scintSlice.x2,
                scintSlice.y1, scintSlice.y2,
                scintSlice.halfZ);
            auto* logicScint = new G4LogicalVolume(solidScint, scint, scintName.c_str());

            new G4PVPlacement(nullptr,
                G4ThreeVector(0.0, 0.0, scintSlice.zCenter),
                logicScint,
                scintName.c_str(),
                fLogicWorld,
                false,
                i,
                true);

            fLogicHadScint.push_back(logicScint);

            auto* steelVis = new G4VisAttributes(G4Colour(0.55, 0.55, 0.60));
            steelVis->SetForceSolid(true);
            logicSteel->SetVisAttributes(steelVis);
        }

        // Layer 3
        const G4double b1Front = layer3FrontZ;
        const G4double b1Back = b1Front + Proposal::kB10SheetThickness;
        const G4double li6Front = b1Back;
        const G4double li6Back = li6Front + Proposal::kLi6Thickness;
        const G4double b2Front = li6Back;
        const G4double b2Back = layer3BackZ;

        auto* solidB1 = new G4Box("B10Sheet1",
            Proposal::kBackHalfX,
            Proposal::kBackHalfY,
            0.5 * Proposal::kB10SheetThickness);
        fLogicB10Sheet1 = new G4LogicalVolume(solidB1, b10Scint, "B10Sheet1");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (b1Front + b1Back)),
            fLogicB10Sheet1,
            "B10Sheet1",
            fLogicWorld,
            false,
            0,
            true);

        auto* solidLi6 = new G4Box("Li6Converter",
            Proposal::kBackHalfX,
            Proposal::kBackHalfY,
            0.5 * Proposal::kLi6Thickness);
        fLogicLi6 = new G4LogicalVolume(solidLi6, li6f, "Li6Converter");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (li6Front + li6Back)),
            fLogicLi6,
            "Li6Converter",
            fLogicWorld,
            false,
            0,
            true);

        auto* solidB2 = new G4Box("B10Sheet2",
            Proposal::kBackHalfX,
            Proposal::kBackHalfY,
            0.5 * Proposal::kB10SheetThickness);
        fLogicB10Sheet2 = new G4LogicalVolume(solidB2, b10Scint, "B10Sheet2");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (b2Front + b2Back)),
            fLogicB10Sheet2,
            "B10Sheet2",
            fLogicWorld,
            false,
            0,
            true);

        fLogicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

        auto* emVis = new G4VisAttributes(G4Colour(0.95, 0.20, 0.20));
        emVis->SetForceSolid(true);
        fLogicEM->SetVisAttributes(emVis);

        auto* hadScintVis = new G4VisAttributes(G4Colour(0.10, 0.85, 0.25));
        hadScintVis->SetForceSolid(true);
        for (auto* lv : fLogicHadScint)
        {
            lv->SetVisAttributes(hadScintVis);
        }

        auto* b10Vis = new G4VisAttributes(G4Colour(0.10, 0.35, 0.95));
        b10Vis->SetForceSolid(true);
        fLogicB10Sheet1->SetVisAttributes(b10Vis);
        fLogicB10Sheet2->SetVisAttributes(b10Vis);

        auto* li6Vis = new G4VisAttributes(G4Colour(0.80, 0.20, 0.80));
        li6Vis->SetForceSolid(true);
        fLogicLi6->SetVisAttributes(li6Vis);

        return physWorld;
    }

    void ConstructSDandField() override
    {
        auto* sdManager = G4SDManager::GetSDMpointer();
        auto* caloSD = new CaloSD("CalorimeterSD");
        sdManager->AddNewDetector(caloSD);

        if (fLogicEM)        SetSensitiveDetector(fLogicEM, caloSD);
        if (fLogicB10Sheet1) SetSensitiveDetector(fLogicB10Sheet1, caloSD);
        if (fLogicLi6)       SetSensitiveDetector(fLogicLi6, caloSD);
        if (fLogicB10Sheet2) SetSensitiveDetector(fLogicB10Sheet2, caloSD);

        for (auto* lv : fLogicHadScint)
        {
            if (lv) SetSensitiveDetector(lv, caloSD);
        }
    }
};

class EventAction : public G4UserEventAction
{
public:
    EventAction()
    {
        fOut.open(Proposal::kCsvFileName, std::ios::out);
        if (!fOut.is_open())
        {
            G4Exception("EventAction::EventAction()",
                "FileOpenError",
                FatalException,
                "Could not open output CSV file.");
        }

        fOut << std::fixed << std::setprecision(6);
        WriteHeader();
    }

    ~EventAction() override
    {
        if (fOut.is_open())
        {
            fOut.close();
        }
    }

    void BeginOfEventAction(const G4Event* event) override
    {
        fCurrentEventID = (event ? event->GetEventID() : -1);

        fEdepEMMeV = 0.0;
        fEMReadoutRecoMeV = 0.0;
        fEMDetectedPE = 0.0;

        fEdepHadEarlyMeV = 0.0;
        fEdepHadMidMeV = 0.0;
        fEdepHadLateMeV = 0.0;
        fEdepB10Sheet1MeV = 0.0;
        fEdepLi6MeV = 0.0;
        fEdepB10Sheet2MeV = 0.0;

        fLayer3EntryCount = 0;
        fLayer3TrackIDs.clear();

        fLi6CaptureCount = 0;
        fB10Sheet1CaptureCount = 0;
        fB10Sheet2CaptureCount = 0;
    }

    void EndOfEventAction(const G4Event*) override
    {
        // Poisson-smear the EM signal; only fires for electron beam
        if (Proposal::IsElectronBeam())
        {
            const G4double meanPE = std::max(0.0, fEdepEMMeV * Proposal::kPbwo4DetectedPEPerMeV);
            fEMDetectedPE = (meanPE > 0.0) ? CLHEP::RandPoisson::shoot(meanPE) : 0.0;

            G4double recoMeV = (Proposal::kPbwo4DetectedPEPerMeV > 0.0)
                ? (fEMDetectedPE / Proposal::kPbwo4DetectedPEPerMeV)
                : 0.0;

            if (Proposal::kEMElectronicNoiseMeV > 0.0)
            {
                recoMeV += CLHEP::RandGauss::shoot(0.0, Proposal::kEMElectronicNoiseMeV);
            }

            fEMReadoutRecoMeV = std::max(0.0, recoMeV);
        }
        else
        {
            fEMDetectedPE = 0.0;
            fEMReadoutRecoMeV = fEdepEMMeV;
        }

        const G4double edepHadTotal = fEdepHadEarlyMeV + fEdepHadMidMeV + fEdepHadLateMeV;
        const G4double edepLayer3Opt = fEdepB10Sheet1MeV + fEdepB10Sheet2MeV;

        const G4double totalSiPMReco = fEdepEMMeV + edepHadTotal + edepLayer3Opt;
        const G4double totalAllReco = totalSiPMReco + fEdepLi6MeV;
        const G4double response = (Proposal::kBeamEnergy > 0.0) ? (totalSiPMReco / (Proposal::kBeamEnergy / MeV)) : 0.0;
        const G4double biasAllChannel = totalAllReco - (Proposal::kBeamEnergy / MeV);

        const G4double eOverH = (edepHadTotal > 0.0) ? (fEdepEMMeV / edepHadTotal) : Proposal::SafeNaN();

        const G4double estimatedEntriesPerSpill = static_cast<G4double>(fLayer3EntryCount) * Proposal::kParticlesPerSpill;
        const G4double fluxPerCm2PerSpill =
            (DetectorConstruction::GetLayer3AreaCm2() > 0.0)
            ? (estimatedEntriesPerSpill / DetectorConstruction::GetLayer3AreaCm2())
            : 0.0;
        const G4double fluxPerCm2PerS =
            ((DetectorConstruction::GetLayer3AreaCm2() > 0.0) && (Proposal::kSpillDuration / s > 0.0))
            ? (estimatedEntriesPerSpill / (DetectorConstruction::GetLayer3AreaCm2() * (Proposal::kSpillDuration / s)))
            : 0.0;

        const G4double b10Sheet1Photons =
            fEdepB10Sheet1MeV * 1000.0 * Proposal::kScintPhotonsPerKeV * Proposal::kOpticalCollectionFactor;
        const G4double b10Sheet2Photons =
            fEdepB10Sheet2MeV * 1000.0 * Proposal::kScintPhotonsPerKeV * Proposal::kOpticalCollectionFactor;

        const G4int totalCapturesThisEvent =
            fLi6CaptureCount + fB10Sheet1CaptureCount + fB10Sheet2CaptureCount;

        ++fEventCount;

        ++fTotalResolutionEventCount;
        const G4double dTotal = totalSiPMReco - fRunningMeanTotalRecoMeV;
        fRunningMeanTotalRecoMeV += dTotal / fTotalResolutionEventCount;
        const G4double dTotal2 = totalSiPMReco - fRunningMeanTotalRecoMeV;
        fRunningM2TotalReco += dTotal * dTotal2;

        if (Proposal::IsElectronBeam())
        {
            ++fEMResolutionEventCount;
            const G4double dEM = fEMReadoutRecoMeV - fRunningMeanEMRecoMeV;
            fRunningMeanEMRecoMeV += dEM / fEMResolutionEventCount;
            const G4double dEM2 = fEMReadoutRecoMeV - fRunningMeanEMRecoMeV;
            fRunningM2EMReco += dEM * dEM2;
        }

        fSumFluxPerCm2PerS += fluxPerCm2PerS;
        fSumFlux2PerCm2PerS += fluxPerCm2PerS * fluxPerCm2PerS;
        fTotalCaptureCount += totalCapturesThisEvent;

        WriteEventRow(totalSiPMReco,
            totalAllReco,
            response,
            biasAllChannel,
            eOverH,
            edepHadTotal,
            edepLayer3Opt,
            estimatedEntriesPerSpill,
            fluxPerCm2PerSpill,
            fluxPerCm2PerS,
            b10Sheet1Photons,
            b10Sheet2Photons,
            totalCapturesThisEvent);
    }

    void WriteRunSummary()
    {
        const G4double meanFlux = (fEventCount > 0) ? (fSumFluxPerCm2PerS / fEventCount) : 0.0;
        const G4double rmsFlux = RunningFluxRMS();

        const G4double measuredEMRes = EMResolutionPercent();
        const G4double uniformEMRes = Proposal::IsElectronBeam()
            ? Proposal::UniformReferenceEMResolutionPercent()
            : Proposal::SafeNaN();

        const G4double absImprovement =
            (std::isfinite(measuredEMRes) && std::isfinite(uniformEMRes))
            ? (uniformEMRes - measuredEMRes)
            : Proposal::SafeNaN();

        const G4double relImprovement =
            Proposal::RelativeImprovementPercent(measuredEMRes, uniformEMRes);

        fOut
            << "RUN_SUMMARY" << ','
            << -1 << ','
            << Proposal::kBeamParticleName << ','
            << (Proposal::kBeamEnergy / MeV) << ','
            << Proposal::BeamEnergyGeV() << ','
            << Proposal::kParticlesPerSpill << ','
            << (Proposal::kSpillDuration / s) << ','
            << DetectorConstruction::GetDetectorDepthCm() << ','
            << DetectorConstruction::GetLayer3AreaCm2() << ','
            << Proposal::TargetEMResolutionPercent() << ','
            << Proposal::UniformReferenceEMResolutionPercent() << ','
            << Proposal::kProposalNeutronFluxMin << ','
            << Proposal::kProposalNeutronFluxMax << ','
            << 0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0 << ','
            << 0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << meanFlux << ','
            << 0 << ','
            << 0 << ','
            << 0 << ','
            << fTotalCaptureCount << ','
            << 0.0 << ','
            << 0.0 << ','
            << 0.0 << ','
            << fTotalCaptureCount << ','
            << 0.0 << ','
            << 0.0 << ','
            << fRunningMeanTotalRecoMeV << ','
            << TotalSigmaMeV() << ','
            << TotalResolutionPercent() << ','
            << (Proposal::IsElectronBeam() ? 1 : 0) << ','
            << (Proposal::IsElectronBeam() ? fRunningMeanEMRecoMeV : Proposal::SafeNaN()) << ','
            << (Proposal::IsElectronBeam() ? EMSigmaMeV() : Proposal::SafeNaN()) << ','
            << measuredEMRes << ','
            << absImprovement << ','
            << relImprovement << ','
            << meanFlux << ','
            << rmsFlux
            << '\n';
    }

    void AccumulateVisibleDeposit(const G4String& volumeName, const G4double edepMeV)
    {
        if (edepMeV <= 0.0)
        {
            return;
        }

        if (volumeName == "EM")
        {
            fEdepEMMeV += edepMeV;
            return;
        }

        if (volumeName.find("HadScint_") == 0)
        {
            const G4int idx = Proposal::HadScintIndexFromName(volumeName);

            if (idx >= 0 && idx < 3)
            {
                fEdepHadEarlyMeV += edepMeV;
            }
            else if (idx >= 3 && idx < 7)
            {
                fEdepHadMidMeV += edepMeV;
            }
            else
            {
                fEdepHadLateMeV += edepMeV;
            }
            return;
        }

        if (volumeName == "B10Sheet1")
        {
            fEdepB10Sheet1MeV += edepMeV;
        }
        else if (volumeName == "Li6Converter")
        {
            fEdepLi6MeV += edepMeV;
        }
        else if (volumeName == "B10Sheet2")
        {
            fEdepB10Sheet2MeV += edepMeV;
        }
    }

    void RecordLayer3Entry(const G4int trackID)
    {
        ++fLayer3EntryCount;
        fLayer3TrackIDs.insert(trackID);
    }

    void RecordCapture(const G4String& volumeName)
    {
        if (volumeName == "Li6Converter")
        {
            ++fLi6CaptureCount;
        }
        else if (volumeName == "B10Sheet1")
        {
            ++fB10Sheet1CaptureCount;
        }
        else if (volumeName == "B10Sheet2")
        {
            ++fB10Sheet2CaptureCount;
        }
    }

private:
    void WriteHeader()
    {
        fOut
            << "row_type,event_id,beam_particle,beam_energy_MeV,beam_energy_GeV,"
            << "particles_per_spill,spill_duration_s,detector_depth_cm,layer3_area_cm2,"
            << "proposal_target_em_resolution_percent,proposal_uniform_reference_em_resolution_percent,"
            << "proposal_neutron_flux_min_n_per_cm2,proposal_neutron_flux_max_n_per_cm2,"
            << "hpge_channel_modeled,"
            << "edep_em_MeV,em_detected_photoelectrons,em_readout_reco_MeV,"
            << "edep_had_early_MeV,edep_had_mid_MeV,edep_had_late_MeV,edep_had_total_MeV,"
            << "edep_b10_sheet1_MeV,edep_li6_MeV,edep_b10_sheet2_MeV,edep_layer3_optical_MeV,"
            << "total_sipm_reco_MeV,total_all_channel_reco_MeV,sipm_response_Erec_over_Ebeam,"
            << "total_all_channel_bias_MeV,e_over_h_proxy,"
            << "layer3_neutron_entries,layer3_unique_neutron_tracks,neutron_entries_estimated_per_spill,"
            << "neutron_flux_n_per_cm2_per_spill,neutron_flux_n_per_cm2_per_s,"
            << "li6_captures,b10_sheet1_captures,b10_sheet2_captures,total_captures,"
            << "b10_sheet1_sipm_photons,b10_sheet2_sipm_photons,thermocouple_proxy_MeV,hpge_capture_proxy_counts,"
            << "running_total_mean_sipm_reco_MeV,running_total_sigma_MeV,running_total_resolution_percent,"
            << "em_resolution_mode_active,running_em_mean_readout_MeV,running_em_sigma_readout_MeV,measured_em_resolution_percent,"
            << "absolute_improvement_percent_points_vs_uniform,relative_improvement_percent_vs_uniform,"
            << "running_mean_flux_n_per_cm2_per_s,running_rms_flux_n_per_cm2_per_s\n";
    }

    G4double TotalSigmaMeV() const
    {
        if (fTotalResolutionEventCount < 2)
        {
            return 0.0;
        }

        const G4double variance = fRunningM2TotalReco / (fTotalResolutionEventCount - 1);
        return (variance > 0.0) ? std::sqrt(variance) : 0.0;
    }

    G4double EMSigmaMeV() const
    {
        if (fEMResolutionEventCount < 2)
        {
            return 0.0;
        }

        const G4double variance = fRunningM2EMReco / (fEMResolutionEventCount - 1);
        return (variance > 0.0) ? std::sqrt(variance) : 0.0;
    }

    G4double TotalResolutionPercent() const
    {
        return (fRunningMeanTotalRecoMeV > 0.0)
            ? (100.0 * TotalSigmaMeV() / fRunningMeanTotalRecoMeV)
            : 0.0;
    }

    // sigma/mean on readout-level observable; NaN for non-electron runs
    G4double EMResolutionPercent() const
    {
        if (!Proposal::IsElectronBeam() || fRunningMeanEMRecoMeV <= 0.0)
        {
            return Proposal::SafeNaN();
        }

        return 100.0 * EMSigmaMeV() / fRunningMeanEMRecoMeV;
    }

    G4double RunningFluxRMS() const
    {
        if (fEventCount < 2)
        {
            return 0.0;
        }

        const G4double mean = fSumFluxPerCm2PerS / fEventCount;
        const G4double variance = (fSumFlux2PerCm2PerS / fEventCount) - mean * mean;
        return (variance > 0.0) ? std::sqrt(variance) : 0.0;
    }

    void WriteEventRow(const G4double totalSiPMReco,
        const G4double totalAllReco,
        const G4double response,
        const G4double biasAllChannel,
        const G4double eOverH,
        const G4double edepHadTotal,
        const G4double edepLayer3Opt,
        const G4double estimatedEntriesPerSpill,
        const G4double fluxPerCm2PerSpill,
        const G4double fluxPerCm2PerS,
        const G4double b10Sheet1Photons,
        const G4double b10Sheet2Photons,
        const G4int totalCapturesThisEvent)
    {
        const G4double measuredEMRes = EMResolutionPercent();
        const G4double uniformEMRes = Proposal::IsElectronBeam()
            ? Proposal::UniformReferenceEMResolutionPercent()
            : Proposal::SafeNaN();

        const G4double absImprovement =
            (std::isfinite(measuredEMRes) && std::isfinite(uniformEMRes))
            ? (uniformEMRes - measuredEMRes)
            : Proposal::SafeNaN();

        const G4double relImprovement =
            Proposal::RelativeImprovementPercent(measuredEMRes, uniformEMRes);

        const G4double runningMeanFlux = (fEventCount > 0) ? (fSumFluxPerCm2PerS / fEventCount) : 0.0;
        const G4double runningRMSFlux = RunningFluxRMS();

        fOut
            << "EVENT" << ','
            << fCurrentEventID << ','
            << Proposal::kBeamParticleName << ','
            << (Proposal::kBeamEnergy / MeV) << ','
            << Proposal::BeamEnergyGeV() << ','
            << Proposal::kParticlesPerSpill << ','
            << (Proposal::kSpillDuration / s) << ','
            << DetectorConstruction::GetDetectorDepthCm() << ','
            << DetectorConstruction::GetLayer3AreaCm2() << ','
            << Proposal::TargetEMResolutionPercent() << ','
            << Proposal::UniformReferenceEMResolutionPercent() << ','
            << Proposal::kProposalNeutronFluxMin << ','
            << Proposal::kProposalNeutronFluxMax << ','
            << 0 << ','
            << fEdepEMMeV << ','
            << fEMDetectedPE << ','
            << fEMReadoutRecoMeV << ','
            << fEdepHadEarlyMeV << ','
            << fEdepHadMidMeV << ','
            << fEdepHadLateMeV << ','
            << edepHadTotal << ','
            << fEdepB10Sheet1MeV << ','
            << fEdepLi6MeV << ','
            << fEdepB10Sheet2MeV << ','
            << edepLayer3Opt << ','
            << totalSiPMReco << ','
            << totalAllReco << ','
            << response << ','
            << biasAllChannel << ','
            << eOverH << ','
            << fLayer3EntryCount << ','
            << static_cast<G4int>(fLayer3TrackIDs.size()) << ','
            << estimatedEntriesPerSpill << ','
            << fluxPerCm2PerSpill << ','
            << fluxPerCm2PerS << ','
            << fLi6CaptureCount << ','
            << fB10Sheet1CaptureCount << ','
            << fB10Sheet2CaptureCount << ','
            << totalCapturesThisEvent << ','
            << b10Sheet1Photons << ','
            << b10Sheet2Photons << ','
            << fEdepLi6MeV << ','
            << totalCapturesThisEvent << ','
            << fRunningMeanTotalRecoMeV << ','
            << TotalSigmaMeV() << ','
            << TotalResolutionPercent() << ','
            << (Proposal::IsElectronBeam() ? 1 : 0) << ','
            << (Proposal::IsElectronBeam() ? fRunningMeanEMRecoMeV : Proposal::SafeNaN()) << ','
            << (Proposal::IsElectronBeam() ? EMSigmaMeV() : Proposal::SafeNaN()) << ','
            << measuredEMRes << ','
            << absImprovement << ','
            << relImprovement << ','
            << runningMeanFlux << ','
            << runningRMSFlux
            << '\n';
    }

private:
    std::ofstream fOut;

    G4int fCurrentEventID = -1;
    G4int fEventCount = 0;

    // Event-level deposits.
    G4double fEdepEMMeV = 0.0;
    G4double fEMDetectedPE = 0.0;
    G4double fEMReadoutRecoMeV = 0.0;

    G4double fEdepHadEarlyMeV = 0.0;
    G4double fEdepHadMidMeV = 0.0;
    G4double fEdepHadLateMeV = 0.0;
    G4double fEdepB10Sheet1MeV = 0.0;
    G4double fEdepLi6MeV = 0.0;
    G4double fEdepB10Sheet2MeV = 0.0;

    G4int fLayer3EntryCount = 0;
    std::set<G4int> fLayer3TrackIDs;

    G4int fLi6CaptureCount = 0;
    G4int fB10Sheet1CaptureCount = 0;
    G4int fB10Sheet2CaptureCount = 0;

    // Running statistics.
    G4int    fTotalResolutionEventCount = 0;
    G4double fRunningMeanTotalRecoMeV = 0.0;
    G4double fRunningM2TotalReco = 0.0;

    G4int    fEMResolutionEventCount = 0;
    G4double fRunningMeanEMRecoMeV = 0.0;
    G4double fRunningM2EMReco = 0.0;

    G4double fSumFluxPerCm2PerS = 0.0;
    G4double fSumFlux2PerCm2PerS = 0.0;
    G4int    fTotalCaptureCount = 0;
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
        if (fEventAction)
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
        fGun = new G4ParticleGun(1);

        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(Proposal::kBeamParticleName);
        if (!particle)
        {
            G4Exception("PrimaryGenerator::PrimaryGenerator()",
                "Beam001",
                FatalException,
                "Requested beam particle was not found.");
        }

        fGun->SetParticleDefinition(particle);
        fGun->SetParticleEnergy(Proposal::kBeamEnergy);
        fGun->SetParticlePosition(G4ThreeVector(0.0, 0.0, -25.0 * cm));
        fGun->SetParticleMomentumDirection(G4ThreeVector(0.0, 0.0, 1.0));
    }

    ~PrimaryGenerator() override
    {
        delete fGun;
    }

    void GeneratePrimaries(G4Event* event) override
    {
        fGun->GeneratePrimaryVertex(event);
    }

private:
    G4ParticleGun* fGun = nullptr;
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

        const auto* preVol = pre->GetPhysicalVolume();
        const auto* postVol = post->GetPhysicalVolume();

        const G4double edepMeV = step->GetTotalEnergyDeposit() / MeV;

        if (preVol && Proposal::IsActiveVolumeName(preVol->GetName()))
        {
            fEventAction->AccumulateVisibleDeposit(preVol->GetName(), edepMeV);
        }

        const bool enteredLayer3 =
            isNeutron &&
            postVol &&
            Proposal::IsLayer3VolumeName(postVol->GetName()) &&
            post->GetStepStatus() == fGeomBoundary &&
            !(preVol && Proposal::IsLayer3VolumeName(preVol->GetName()));

        if (enteredLayer3)
        {
            fEventAction->RecordLayer3Entry(track->GetTrackID());
        }

        const auto* proc = post->GetProcessDefinedStep();
        const bool isCapture = isNeutron && proc && proc->GetProcessName() == "nCapture";

        if (isCapture && preVol && Proposal::IsLayer3VolumeName(preVol->GetName()))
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

    // HP neutron transport always on; EM4 only for electron runs
    auto* physics = new FTFP_BERT_HP();
    if (Proposal::IsElectronBeam() && Proposal::kUseEMOption4ForElectronMode)
    {
        physics->ReplacePhysics(new G4EmStandardPhysics_option4());
    }
    runManager->SetUserInitialization(physics);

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