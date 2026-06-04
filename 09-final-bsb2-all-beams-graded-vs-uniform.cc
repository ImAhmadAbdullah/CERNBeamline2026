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

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace Proposal
{
    // false = volume-matched uniform control geometry
    constexpr G4bool kUseGradedGeometry = true;

    constexpr G4int kEventsPerEnergyPoint = 100;

    constexpr G4double kElectronScanEnergiesMeV[] = { 100.0, 200.0, 300.0, 400.0, 500.0 };
    constexpr size_t   kNumElectronScanPoints = sizeof(kElectronScanEnergiesMeV) / sizeof(kElectronScanEnergiesMeV[0]);

    // set true to add pion/proton/muon runs after the electron scan
    constexpr G4bool kRunPionStudy = false;
    constexpr G4bool kRunProtonStudy = false;
    constexpr G4bool kRunMuonStudy = false;

    constexpr G4int kOptionalEventsPerPoint = 100;

    constexpr G4double kParticlesPerSpill = 1.0e6;
    constexpr G4double kSpillDuration = 0.4 * s;

    constexpr const char* kEventCsvFileName = "graded_uniform_scan_events.csv";
    constexpr const char* kSummaryCsvFileName = "graded_uniform_scan_summary.csv";
    constexpr const char* kResolutionCsvFileName = "graded_uniform_resolution_fit.csv";

    constexpr G4double kTargetGradedStochasticTermPercent = 12.0;
    constexpr G4double kReferenceUniformStochasticTermPercent = 13.64;

    constexpr G4double kProposalNeutronFluxMin = 1.0e6; // n / cm^2
    constexpr G4double kProposalNeutronFluxMax = 1.0e8; // n / cm^2

    constexpr G4double kFrontHalfX = 2.5 * cm; // 5 cm front face
    constexpr G4double kFrontHalfY = 2.5 * cm;
    constexpr G4double kMidHalfX = 3.5 * cm; // 7 cm mid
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
    constexpr G4double kSiPMPhotonDetectionEfficiency = 0.25;
    constexpr G4double kB10MassFraction = 0.05;

    // EM readout — only active when beam is e-/e+
    constexpr G4bool   kUseEMOption4ForElectronMode = true;
    constexpr G4double kPbwo4DetectedPEPerMeV = 4.5;      // effective detected photoelectrons / MeV
    constexpr G4double kEMElectronicNoiseMeV = 1.0;      // explicit noise term

    constexpr G4double kWorldHalfSize = 1.0 * m;
    constexpr G4double kDetectorDepth = kEMThickness + kHadThickness + kLayer3Thickness;

    enum class BeamMode
    {
        Electron,
        Pion,
        Proton,
        Muon
    };

    struct BeamPoint
    {
        BeamMode mode = BeamMode::Electron;
        G4String particleName = "e-";
        G4double energy = 100.0 * MeV;
        G4int events = 100;
        G4String label = "e_100MeV";
    };

    inline G4String GeometryLabel()
    {
        return kUseGradedGeometry ? "graded" : "uniform";
    }

    inline G4String BeamModeLabel(const BeamMode mode)
    {
        switch (mode)
        {
        case BeamMode::Electron: return "electron";
        case BeamMode::Pion:     return "pion";
        case BeamMode::Proton:   return "proton";
        case BeamMode::Muon:     return "muon";
        default:                 return "unknown";
        }
    }

    inline bool IsElectronMode(const BeamMode mode)
    {
        return mode == BeamMode::Electron;
    }

    inline G4double SafeNaN()
    {
        return std::numeric_limits<G4double>::quiet_NaN();
    }

    inline G4double Lerp(const G4double a, const G4double b, const G4double t)
    {
        return a + (b - a) * t;
    }

    inline G4double RelativeImprovementPercent(const G4double measured, const G4double reference)
    {
        if (!std::isfinite(measured) || !std::isfinite(reference) || reference <= 0.0)
        {
            return SafeNaN();
        }
        return 100.0 * (reference - measured) / reference;
    }

    inline G4double StochasticResolutionPercent(const G4double stochasticTermPercent, const G4double energyMeV)
    {
        const G4double eGeV = energyMeV / 1000.0;
        if (eGeV <= 0.0)
        {
            return SafeNaN();
        }
        return stochasticTermPercent / std::sqrt(eGeV);
    }

    inline G4double AverageHalf(const G4double a, const G4double b)
    {
        return 0.5 * (a + b);
    }

    // Volume-matched uniform control dimensions.
    // average of front/back half-widths — preserves material depth for fair comparison
    inline G4double UniformEMHalfX() { return AverageHalf(kFrontHalfX, kMidHalfX); }
    inline G4double UniformEMHalfY() { return AverageHalf(kFrontHalfY, kMidHalfY); }
    inline G4double UniformHadHalfX() { return AverageHalf(kMidHalfX, kBackHalfX); }
    inline G4double UniformHadHalfY() { return AverageHalf(kMidHalfY, kBackHalfY); }
    inline G4double UniformLayer3HalfX() { return kBackHalfX; }
    inline G4double UniformLayer3HalfY() { return kBackHalfY; }

    inline bool IsLayer3VolumeName(const G4String& name)
    {
        return (name == "B10Sheet1" || name == "Li6Converter" || name == "B10Sheet2");
    }

    inline bool IsActiveVolumeName(const G4String& name)
    {
        return (name == "EM" || name.find("HadScint_") == 0 || IsLayer3VolumeName(name));
    }

    inline G4int HadScintIndexFromName(const G4String& name)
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

    inline DepthSlice MakeSlice(const G4double zFront,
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

    inline std::vector<BeamPoint> BuildBeamPlan()
    {
        std::vector<BeamPoint> plan;

        for (size_t i = 0; i < kNumElectronScanPoints; ++i)
        {
            BeamPoint p;
            p.mode = BeamMode::Electron;
            p.particleName = "e-";
            p.energy = kElectronScanEnergiesMeV[i] * MeV;
            p.events = kEventsPerEnergyPoint;

            std::ostringstream os;
            os << "e_" << static_cast<int>(kElectronScanEnergiesMeV[i]) << "MeV";
            p.label = os.str();
            plan.push_back(p);
        }

        if (kRunPionStudy)
        {
            plan.push_back({ BeamMode::Pion, "pi-", 1.0 * GeV, kOptionalEventsPerPoint, "pi_1GeV" });
            plan.push_back({ BeamMode::Pion, "pi-", 2.0 * GeV, kOptionalEventsPerPoint, "pi_2GeV" });
            plan.push_back({ BeamMode::Pion, "pi-", 3.0 * GeV, kOptionalEventsPerPoint, "pi_3GeV" });
        }

        if (kRunProtonStudy)
        {
            plan.push_back({ BeamMode::Proton, "proton", 2.0 * GeV, kOptionalEventsPerPoint, "p_2GeV" });
        }

        if (kRunMuonStudy)
        {
            plan.push_back({ BeamMode::Muon, "mu-", 1.0 * GeV, kOptionalEventsPerPoint, "mu_1GeV" });
            plan.push_back({ BeamMode::Muon, "mu-", 3.0 * GeV, kOptionalEventsPerPoint, "mu_3GeV" });
        }

        return plan;
    }
}

class RunConfig
{
public:
    static RunConfig& Instance()
    {
        static RunConfig instance;
        return instance;
    }

    void SetBeamPlan(const std::vector<Proposal::BeamPoint>& plan)
    {
        fPlan = plan;
        fCurrentIndex = 0;
    }

    const Proposal::BeamPoint& CurrentPoint() const
    {
        return fPlan.at(fCurrentIndex);
    }

    size_t CurrentIndex() const
    {
        return fCurrentIndex;
    }

    size_t Size() const
    {
        return fPlan.size();
    }

    void Advance()
    {
        if (fCurrentIndex + 1 < fPlan.size())
        {
            ++fCurrentIndex;
        }
    }

private:
    std::vector<Proposal::BeamPoint> fPlan;
    size_t fCurrentIndex = 0;
};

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
        const G4double halfX = Proposal::kUseGradedGeometry ? Proposal::kBackHalfX : Proposal::UniformLayer3HalfX();
        const G4double halfY = Proposal::kUseGradedGeometry ? Proposal::kBackHalfY : Proposal::UniformLayer3HalfY();
        return (2.0 * halfX / cm) * (2.0 * halfY / cm);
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

        // Layer 1.
        if (Proposal::kUseGradedGeometry)
        {
            auto* solidEM = new G4Trd("EM",
                Proposal::kFrontHalfX, Proposal::kMidHalfX,
                Proposal::kFrontHalfY, Proposal::kMidHalfY,
                0.5 * Proposal::kEMThickness);
            fLogicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");
        }
        else
        {
            auto* solidEM = new G4Box("EM",
                Proposal::UniformEMHalfX(),
                Proposal::UniformEMHalfY(),
                0.5 * Proposal::kEMThickness);
            fLogicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");
        }

        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (emFrontZ + emBackZ)),
            fLogicEM,
            "EM",
            fLogicWorld,
            false,
            0,
            true);

        // Layer 2.
        fLogicHadScint.clear();
        fLogicHadScint.reserve(Proposal::kHadCells);

        for (G4int i = 0; i < Proposal::kHadCells; ++i)
        {
            const G4double cellFront = hadFrontZ + i * (Proposal::kSteelThickness + Proposal::kHadScintThickness);

            const G4double steelFront = cellFront;
            const G4double steelBack = steelFront + Proposal::kSteelThickness;
            const G4double scintFront = steelBack;
            const G4double scintBack = scintFront + Proposal::kHadScintThickness;

            const std::string steelName = "HadSteel_" + std::to_string(i);
            const std::string scintName = "HadScint_" + std::to_string(i);

            G4LogicalVolume* logicSteel = nullptr;
            G4LogicalVolume* logicScint = nullptr;
            G4double steelCenterZ = 0.5 * (steelFront + steelBack);
            G4double scintCenterZ = 0.5 * (scintFront + scintBack);

            if (Proposal::kUseGradedGeometry)
            {
                const auto steelSlice = Proposal::MakeSlice(steelFront, steelBack,
                    hadFrontZ, hadBackZ,
                    Proposal::kMidHalfX, Proposal::kBackHalfX,
                    Proposal::kMidHalfY, Proposal::kBackHalfY);

                const auto scintSlice = Proposal::MakeSlice(scintFront, scintBack,
                    hadFrontZ, hadBackZ,
                    Proposal::kMidHalfX, Proposal::kBackHalfX,
                    Proposal::kMidHalfY, Proposal::kBackHalfY);

                auto* solidSteel = new G4Trd(steelName.c_str(),
                    steelSlice.x1, steelSlice.x2,
                    steelSlice.y1, steelSlice.y2,
                    steelSlice.halfZ);
                logicSteel = new G4LogicalVolume(solidSteel, steel, steelName.c_str());
                steelCenterZ = steelSlice.zCenter;

                auto* solidScint = new G4Trd(scintName.c_str(),
                    scintSlice.x1, scintSlice.x2,
                    scintSlice.y1, scintSlice.y2,
                    scintSlice.halfZ);
                logicScint = new G4LogicalVolume(solidScint, scint, scintName.c_str());
                scintCenterZ = scintSlice.zCenter;
            }
            else
            {
                auto* solidSteel = new G4Box(steelName.c_str(),
                    Proposal::UniformHadHalfX(),
                    Proposal::UniformHadHalfY(),
                    0.5 * Proposal::kSteelThickness);
                logicSteel = new G4LogicalVolume(solidSteel, steel, steelName.c_str());

                auto* solidScint = new G4Box(scintName.c_str(),
                    Proposal::UniformHadHalfX(),
                    Proposal::UniformHadHalfY(),
                    0.5 * Proposal::kHadScintThickness);
                logicScint = new G4LogicalVolume(solidScint, scint, scintName.c_str());
            }

            new G4PVPlacement(nullptr,
                G4ThreeVector(0.0, 0.0, steelCenterZ),
                logicSteel,
                steelName.c_str(),
                fLogicWorld,
                false,
                i,
                true);

            new G4PVPlacement(nullptr,
                G4ThreeVector(0.0, 0.0, scintCenterZ),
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

        // Layer 3.
        const G4double b1Front = layer3FrontZ;
        const G4double b1Back = b1Front + Proposal::kB10SheetThickness;
        const G4double li6Front = b1Back;
        const G4double li6Back = li6Front + Proposal::kLi6Thickness;
        const G4double b2Front = li6Back;
        const G4double b2Back = layer3BackZ;

        const G4double layer3HalfX = Proposal::kUseGradedGeometry ? Proposal::kBackHalfX : Proposal::UniformLayer3HalfX();
        const G4double layer3HalfY = Proposal::kUseGradedGeometry ? Proposal::kBackHalfY : Proposal::UniformLayer3HalfY();

        auto* solidB1 = new G4Box("B10Sheet1", layer3HalfX, layer3HalfY, 0.5 * Proposal::kB10SheetThickness);
        fLogicB10Sheet1 = new G4LogicalVolume(solidB1, b10Scint, "B10Sheet1");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (b1Front + b1Back)),
            fLogicB10Sheet1,
            "B10Sheet1",
            fLogicWorld,
            false,
            0,
            true);

        auto* solidLi6 = new G4Box("Li6Converter", layer3HalfX, layer3HalfY, 0.5 * Proposal::kLi6Thickness);
        fLogicLi6 = new G4LogicalVolume(solidLi6, li6f, "Li6Converter");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (li6Front + li6Back)),
            fLogicLi6,
            "Li6Converter",
            fLogicWorld,
            false,
            0,
            true);

        auto* solidB2 = new G4Box("B10Sheet2", layer3HalfX, layer3HalfY, 0.5 * Proposal::kB10SheetThickness);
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
    struct RunStats
    {
        G4int beamIndex = -1;
        Proposal::BeamMode mode = Proposal::BeamMode::Electron;
        G4String particleName = "e-";
        G4double beamEnergyMeV = 0.0;
        G4int eventCount = 0;

        G4double sumRawEMRecoMeV = 0.0;
        G4double sumRawEMReco2MeV = 0.0;
        G4double sumCalibratedEMRecoMeV = 0.0;
        G4double sumCalibratedEMReco2MeV = 0.0;
        G4double calibrationFactor = 1.0;

        G4double sumTotalRecoMeV = 0.0;
        G4double sumTotalReco2MeV = 0.0;

        G4double sumFlux = 0.0;
        G4double sumFlux2 = 0.0;
        G4int totalCaptures = 0;
        G4int totalLayer3Entries = 0;

        G4double sumHadEdepMeV = 0.0;
        G4double sumLayer3OpticalMeV = 0.0;
    };

    EventAction()
    {
        fEventOut.open(Proposal::kEventCsvFileName, std::ios::out);
        if (!fEventOut.is_open())
        {
            G4Exception("EventAction::EventAction()", "FileOpenError", FatalException, "Could not open event CSV file.");
        }

        fSummaryOut.open(Proposal::kSummaryCsvFileName, std::ios::out);
        if (!fSummaryOut.is_open())
        {
            G4Exception("EventAction::EventAction()", "FileOpenError", FatalException, "Could not open summary CSV file.");
        }

        fResolutionOut.open(Proposal::kResolutionCsvFileName, std::ios::out);
        if (!fResolutionOut.is_open())
        {
            G4Exception("EventAction::EventAction()", "FileOpenError", FatalException, "Could not open resolution CSV file.");
        }

        fEventOut << std::fixed << std::setprecision(6);
        fSummaryOut << std::fixed << std::setprecision(6);
        fResolutionOut << std::fixed << std::setprecision(6);

        WriteHeaders();
    }

    ~EventAction() override
    {
        if (fEventOut.is_open()) fEventOut.close();
        if (fSummaryOut.is_open()) fSummaryOut.close();
        if (fResolutionOut.is_open()) fResolutionOut.close();
    }

    void BeginRunPoint()
    {
        const auto& point = RunConfig::Instance().CurrentPoint();
        const size_t idx = RunConfig::Instance().CurrentIndex();

        fCurrentStats = RunStats{};
        fCurrentStats.beamIndex = static_cast<G4int>(idx);
        fCurrentStats.mode = point.mode;
        fCurrentStats.particleName = point.particleName;
        fCurrentStats.beamEnergyMeV = point.energy / MeV;
    }

    void EndRunPoint()
    {
        if (fCurrentStats.eventCount <= 0)
        {
            return;
        }

        const G4double meanRaw = fCurrentStats.sumRawEMRecoMeV / fCurrentStats.eventCount;
        const G4double beamE = fCurrentStats.beamEnergyMeV;
        const G4double calibrationFactor = (meanRaw > 0.0) ? (beamE / meanRaw) : 1.0;
        fCurrentStats.calibrationFactor = calibrationFactor;

        const G4double meanCal = fCurrentStats.sumCalibratedEMRecoMeV / fCurrentStats.eventCount;
        const G4double sigmaCal = Sigma(fCurrentStats.sumCalibratedEMRecoMeV,
            fCurrentStats.sumCalibratedEMReco2MeV,
            fCurrentStats.eventCount);
        const G4double resolutionCalPercent = (meanCal > 0.0) ? 100.0 * sigmaCal / meanCal : Proposal::SafeNaN();

        const G4double meanTotal = fCurrentStats.sumTotalRecoMeV / fCurrentStats.eventCount;
        const G4double sigmaTotal = Sigma(fCurrentStats.sumTotalRecoMeV,
            fCurrentStats.sumTotalReco2MeV,
            fCurrentStats.eventCount);
        const G4double totalResolutionPercent = (meanTotal > 0.0) ? 100.0 * sigmaTotal / meanTotal : Proposal::SafeNaN();

        const G4double avgFlux = fCurrentStats.sumFlux / fCurrentStats.eventCount;
        const G4double rmsFlux = Sigma(fCurrentStats.sumFlux,
            fCurrentStats.sumFlux2,
            fCurrentStats.eventCount);

        const G4double targetRes = Proposal::IsElectronMode(fCurrentStats.mode)
            ? Proposal::StochasticResolutionPercent(Proposal::kTargetGradedStochasticTermPercent, fCurrentStats.beamEnergyMeV)
            : Proposal::SafeNaN();

        fSummaryOut
            << fCurrentStats.beamIndex << ','
            << Proposal::GeometryLabel() << ','
            << Proposal::BeamModeLabel(fCurrentStats.mode) << ','
            << fCurrentStats.particleName << ','
            << fCurrentStats.beamEnergyMeV << ','
            << fCurrentStats.eventCount << ','
            << calibrationFactor << ','
            << meanRaw << ','
            << meanCal << ','
            << sigmaCal << ','
            << resolutionCalPercent << ','
            << totalResolutionPercent << ','
            << targetRes << ','
            << avgFlux << ','
            << rmsFlux << ','
            << fCurrentStats.totalLayer3Entries << ','
            << fCurrentStats.totalCaptures << ','
            << (fCurrentStats.sumHadEdepMeV / fCurrentStats.eventCount) << ','
            << (fCurrentStats.sumLayer3OpticalMeV / fCurrentStats.eventCount)
            << '\n';

        if (Proposal::IsElectronMode(fCurrentStats.mode))
        {
            fElectronEnergiesGeV.push_back(fCurrentStats.beamEnergyMeV / 1000.0);
            fElectronResolutionPercent.push_back(resolutionCalPercent);
        }
    }

    void FinalizeGlobalSummary()
    {
        if (fElectronEnergiesGeV.size() < 2)
        {
            return;
        }

        // least-squares fit: resolution = a/sqrt(E), x = 1/sqrt(E[GeV])
        G4double sumX2 = 0.0;
        G4double sumXY = 0.0;

        for (size_t i = 0; i < fElectronEnergiesGeV.size(); ++i)
        {
            const G4double eGeV = fElectronEnergiesGeV[i];
            const G4double y = fElectronResolutionPercent[i];
            if (eGeV <= 0.0 || !std::isfinite(y))
            {
                continue;
            }
            const G4double x = 1.0 / std::sqrt(eGeV);
            sumX2 += x * x;
            sumXY += x * y;
        }

        const G4double fittedA = (sumX2 > 0.0) ? (sumXY / sumX2) : Proposal::SafeNaN();
        const G4double expectedA = Proposal::kUseGradedGeometry
            ? Proposal::kTargetGradedStochasticTermPercent
            : Proposal::kReferenceUniformStochasticTermPercent;
        const G4double improvementVsReference = Proposal::kUseGradedGeometry
            ? Proposal::RelativeImprovementPercent(fittedA, Proposal::kReferenceUniformStochasticTermPercent)
            : 0.0;

        fResolutionOut
            << "geometry,fitted_stochastic_term_percent,expected_term_percent,reference_uniform_term_percent,relative_improvement_vs_13p64_percent\n";
        fResolutionOut
            << Proposal::GeometryLabel() << ','
            << fittedA << ','
            << expectedA << ','
            << Proposal::kReferenceUniformStochasticTermPercent << ','
            << improvementVsReference << '\n';
    }

    void BeginOfEventAction(const G4Event* event) override
    {
        fCurrentEventID = (event ? event->GetEventID() : -1);

        fEdepEMMeV = 0.0;
        fEMReadoutRawRecoMeV = 0.0;
        fEMReadoutCalibratedRecoMeV = 0.0;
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
        const auto& point = RunConfig::Instance().CurrentPoint();

        if (Proposal::IsElectronMode(point.mode))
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

            fEMReadoutRawRecoMeV = std::max(0.0, recoMeV);
        }
        else
        {
            fEMDetectedPE = 0.0;
            fEMReadoutRawRecoMeV = fEdepEMMeV;
        }

        // running in-situ calibration using accumulated mean from previous events
        const G4double priorMeanRaw = (fCurrentStats.eventCount > 0)
            ? (fCurrentStats.sumRawEMRecoMeV / fCurrentStats.eventCount)
            : fEMReadoutRawRecoMeV;
        const G4double beamMeV = point.energy / MeV;
        const G4double calib = (priorMeanRaw > 0.0) ? (beamMeV / priorMeanRaw) : 1.0;
        fEMReadoutCalibratedRecoMeV = calib * fEMReadoutRawRecoMeV;

        const G4double edepHadTotal = fEdepHadEarlyMeV + fEdepHadMidMeV + fEdepHadLateMeV;
        const G4double edepLayer3Opt = fEdepB10Sheet1MeV + fEdepB10Sheet2MeV;
        const G4double totalSiPMReco = fEMReadoutCalibratedRecoMeV + edepHadTotal + edepLayer3Opt;
        const G4double totalAllReco = totalSiPMReco + fEdepLi6MeV;
        const G4double response = (beamMeV > 0.0) ? (totalSiPMReco / beamMeV) : 0.0;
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

        const G4double b10Sheet1PE = b10Sheet1Photons * Proposal::kSiPMPhotonDetectionEfficiency;
        const G4double b10Sheet2PE = b10Sheet2Photons * Proposal::kSiPMPhotonDetectionEfficiency;

        const G4int totalCapturesThisEvent = fLi6CaptureCount + fB10Sheet1CaptureCount + fB10Sheet2CaptureCount;

        ++fCurrentStats.eventCount;
        fCurrentStats.sumRawEMRecoMeV += fEMReadoutRawRecoMeV;
        fCurrentStats.sumRawEMReco2MeV += fEMReadoutRawRecoMeV * fEMReadoutRawRecoMeV;
        fCurrentStats.sumCalibratedEMRecoMeV += fEMReadoutCalibratedRecoMeV;
        fCurrentStats.sumCalibratedEMReco2MeV += fEMReadoutCalibratedRecoMeV * fEMReadoutCalibratedRecoMeV;
        fCurrentStats.sumTotalRecoMeV += totalSiPMReco;
        fCurrentStats.sumTotalReco2MeV += totalSiPMReco * totalSiPMReco;
        fCurrentStats.sumFlux += fluxPerCm2PerS;
        fCurrentStats.sumFlux2 += fluxPerCm2PerS * fluxPerCm2PerS;
        fCurrentStats.totalCaptures += totalCapturesThisEvent;
        fCurrentStats.totalLayer3Entries += fLayer3EntryCount;
        fCurrentStats.sumHadEdepMeV += edepHadTotal;
        fCurrentStats.sumLayer3OpticalMeV += edepLayer3Opt;

        fEventOut
            << fCurrentStats.beamIndex << ','
            << Proposal::GeometryLabel() << ','
            << Proposal::BeamModeLabel(point.mode) << ','
            << point.particleName << ','
            << fCurrentEventID << ','
            << (point.energy / MeV) << ','
            << fEdepEMMeV << ','
            << fEMDetectedPE << ','
            << fEMReadoutRawRecoMeV << ','
            << fEMReadoutCalibratedRecoMeV << ','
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
            << eOverH << ','
            << fLayer3EntryCount << ','
            << static_cast<G4int>(fLayer3TrackIDs.size()) << ','
            << fluxPerCm2PerSpill << ','
            << fluxPerCm2PerS << ','
            << fLi6CaptureCount << ','
            << fB10Sheet1CaptureCount << ','
            << fB10Sheet2CaptureCount << ','
            << totalCapturesThisEvent << ','
            << b10Sheet1Photons << ','
            << b10Sheet2Photons << ','
            << b10Sheet1PE << ','
            << b10Sheet2PE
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
            if (idx >= 0 && idx < 3)      fEdepHadEarlyMeV += edepMeV;
            else if (idx >= 3 && idx < 7) fEdepHadMidMeV += edepMeV;
            else                          fEdepHadLateMeV += edepMeV;
            return;
        }

        if (volumeName == "B10Sheet1")      fEdepB10Sheet1MeV += edepMeV;
        else if (volumeName == "Li6Converter") fEdepLi6MeV += edepMeV;
        else if (volumeName == "B10Sheet2")    fEdepB10Sheet2MeV += edepMeV;
    }

    void RecordLayer3Entry(const G4int trackID)
    {
        ++fLayer3EntryCount;
        fLayer3TrackIDs.insert(trackID);
    }

    void RecordCapture(const G4String& volumeName)
    {
        if (volumeName == "Li6Converter")      ++fLi6CaptureCount;
        else if (volumeName == "B10Sheet1")   ++fB10Sheet1CaptureCount;
        else if (volumeName == "B10Sheet2")   ++fB10Sheet2CaptureCount;
    }

private:
    void WriteHeaders()
    {
        fEventOut
            << "beam_index,geometry,beam_mode,beam_particle,event_id,beam_energy_MeV,"
            << "edep_em_MeV,em_detected_photoelectrons,em_readout_raw_reco_MeV,em_readout_calibrated_reco_MeV,"
            << "edep_had_early_MeV,edep_had_mid_MeV,edep_had_late_MeV,edep_had_total_MeV,"
            << "edep_b10_sheet1_MeV,edep_li6_MeV,edep_b10_sheet2_MeV,edep_layer3_optical_MeV,"
            << "total_sipm_reco_MeV,total_all_channel_reco_MeV,sipm_response_Erec_over_Ebeam,e_over_h_proxy,"
            << "layer3_neutron_entries,layer3_unique_neutron_tracks,neutron_flux_n_per_cm2_per_spill,neutron_flux_n_per_cm2_per_s,"
            << "li6_captures,b10_sheet1_captures,b10_sheet2_captures,total_captures,"
            << "b10_sheet1_sipm_photons,b10_sheet2_sipm_photons,b10_sheet1_detected_pe,b10_sheet2_detected_pe\n";

        fSummaryOut
            << "beam_index,geometry,beam_mode,beam_particle,beam_energy_MeV,event_count,calibration_factor,"
            << "mean_em_raw_reco_MeV,mean_em_calibrated_reco_MeV,em_sigma_calibrated_MeV,em_resolution_percent,"
            << "total_resolution_percent,target_12percent_over_sqrtE_resolution_percent,mean_flux_n_per_cm2_per_s,rms_flux_n_per_cm2_per_s,"
            << "total_layer3_entries,total_captures,mean_hadronic_visible_MeV,mean_layer3_optical_MeV\n";
    }

    static G4double Sigma(const G4double sum, const G4double sum2, const G4int n)
    {
        if (n < 2)
        {
            return 0.0;
        }
        const G4double mean = sum / n;
        const G4double variance = (sum2 / n) - mean * mean;
        return (variance > 0.0) ? std::sqrt(variance) : 0.0;
    }

private:
    std::ofstream fEventOut;
    std::ofstream fSummaryOut;
    std::ofstream fResolutionOut;

    RunStats fCurrentStats;
    std::vector<G4double> fElectronEnergiesGeV;
    std::vector<G4double> fElectronResolutionPercent;

    G4int fCurrentEventID = -1;

    G4double fEdepEMMeV = 0.0;
    G4double fEMDetectedPE = 0.0;
    G4double fEMReadoutRawRecoMeV = 0.0;
    G4double fEMReadoutCalibratedRecoMeV = 0.0;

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
};

class RunAction : public G4UserRunAction
{
public:
    explicit RunAction(EventAction* eventAction)
        : fEventAction(eventAction)
    {
    }

    void BeginOfRunAction(const G4Run*) override
    {
        if (fEventAction)
        {
            fEventAction->BeginRunPoint();
        }
    }

    void EndOfRunAction(const G4Run*) override
    {
        if (fEventAction)
        {
            fEventAction->EndRunPoint();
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
        ApplyCurrentBeam();
    }

    ~PrimaryGenerator() override
    {
        delete fGun;
    }

    void ApplyCurrentBeam()
    {
        const auto& point = RunConfig::Instance().CurrentPoint();

        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(point.particleName);
        if (!particle)
        {
            G4Exception("PrimaryGenerator::ApplyCurrentBeam()", "Beam001", FatalException, "Requested beam particle was not found.");
        }

        fGun->SetParticleDefinition(particle);
        fGun->SetParticleEnergy(point.energy);
        fGun->SetParticlePosition(G4ThreeVector(0.0, 0.0, -25.0 * cm));
        fGun->SetParticleMomentumDirection(G4ThreeVector(0.0, 0.0, 1.0));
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
    ActionInitialization(PrimaryGenerator*& generatorOut, EventAction*& eventOut)
        : fGeneratorOut(generatorOut), fEventOut(eventOut)
    {
    }

    void Build() const override
    {
        auto* generator = new PrimaryGenerator();
        auto* eventAction = new EventAction();

        fGeneratorOut = generator;
        fEventOut = eventAction;

        SetUserAction(generator);
        SetUserAction(eventAction);
        SetUserAction(new RunAction(eventAction));
        SetUserAction(new SteppingAction(eventAction));
    }

private:
    PrimaryGenerator*& fGeneratorOut;
    EventAction*& fEventOut;
};

int main(int argc, char** argv)
{
    auto plan = Proposal::BuildBeamPlan();
    if (plan.empty())
    {
        G4Exception("main", "Plan000", FatalException, "Beam plan is empty.");
    }
    RunConfig::Instance().SetBeamPlan(plan);

    auto* runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
    runManager->SetUserInitialization(new DetectorConstruction());

    auto* physics = new FTFP_BERT_HP();
    if (Proposal::kUseEMOption4ForElectronMode)
    {
        physics->ReplacePhysics(new G4EmStandardPhysics_option4());
    }
    runManager->SetUserInitialization(physics);

    PrimaryGenerator* primaryGenerator = nullptr;
    EventAction* eventAction = nullptr;
    runManager->SetUserInitialization(new ActionInitialization(primaryGenerator, eventAction));
    runManager->Initialize();

    if (!primaryGenerator || !eventAction)
    {
        G4Exception("main", "Init001", FatalException, "User actions were not initialized correctly.");
    }

    auto* uiManager = G4UImanager::GetUIpointer();
    uiManager->ApplyCommand("/run/verbose 0");
    uiManager->ApplyCommand("/event/verbose 0");
    uiManager->ApplyCommand("/tracking/verbose 0");

    if (argc > 1)
    {
        G4String command = "/control/execute ";
        uiManager->ApplyCommand(command + G4String(argv[1]));
    }

    for (size_t i = 0; i < RunConfig::Instance().Size(); ++i)
    {
        primaryGenerator->ApplyCurrentBeam();

        const auto& point = RunConfig::Instance().CurrentPoint();
        G4cout << "\n=== Running beam point " << i
            << " | geometry=" << Proposal::GeometryLabel()
            << " | particle=" << point.particleName
            << " | energy=" << (point.energy / MeV) << " MeV"
            << " | events=" << point.events
            << " ===" << G4endl;

        runManager->BeamOn(point.events);

        if (i + 1 < RunConfig::Instance().Size())
        {
            RunConfig::Instance().Advance();
        }
    }

    eventAction->FinalizeGlobalSummary();

    if (argc == 1) // no macro arg → drop into interactive viewer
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
