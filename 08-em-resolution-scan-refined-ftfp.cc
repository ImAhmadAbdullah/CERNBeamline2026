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
#include <sstream>
#include <iostream>

namespace Config
{
    constexpr bool kUseGradedGeometry = true; // false = uniform control
    constexpr const char* kBeamParticleName = "e-";
    constexpr int kEventsPerEnergy = 5000;

    constexpr double kScanEnergiesMeV[] = { 425, 450, 475, 500 };
    constexpr int kNumScanEnergies = sizeof(kScanEnergiesMeV) / sizeof(kScanEnergiesMeV[0]);

    constexpr const char* kEventCsvFile = "scan_events.csv";
    constexpr const char* kRunCsvFile = "scan_summary.csv";
    constexpr const char* kFitCsvFile = "scan_fit.csv";

    constexpr double kTargetGradedTermPercent = 12.0;
    constexpr double kReferenceUniformTermPercent = 13.64;

    constexpr double kParticlesPerSpill = 1.0e6;
    constexpr double kSpillDuration = 0.4 * s;

    constexpr double kFrontHalfX = 2.5 * cm;  // 5 cm
    constexpr double kFrontHalfY = 2.5 * cm;
    constexpr double kMidHalfX = 3.5 * cm;  // 7 cm
    constexpr double kMidHalfY = 3.5 * cm;
    constexpr double kBackHalfX = 5.0 * cm;  // 10 cm
    constexpr double kBackHalfY = 5.0 * cm;

    constexpr double kEMThickness = 6.0 * cm;

    constexpr int    kHadCells = 10;
    constexpr double kSteelThickness = 1.5 * cm;
    constexpr double kHadScintThickness = 0.5 * cm;
    constexpr double kHadThickness = kHadCells * (kSteelThickness + kHadScintThickness);

    constexpr double kLayer3Thickness = 2.0 * cm;
    constexpr double kB10SheetThickness = 1.0 * mm;
    constexpr double kLi6Thickness = kLayer3Thickness - 2.0 * kB10SheetThickness;

    constexpr double kScintPhotonsPerKeV = 50.0;
    constexpr double kOpticalCollectionFactor = 0.08;
    constexpr double kB10MassFraction = 0.05;

    constexpr bool   kUseEMOption4 = true;
    constexpr double kPbwo4DetectedPEPerMeV = 4.5;
    constexpr double kEMElectronicNoiseMeV = 1.0;

    constexpr double kWorldHalfSize = 1.0 * m;
    constexpr double kDetectorDepth = kEMThickness + kHadThickness + kLayer3Thickness;

    inline double SafeNaN()
    {
        return std::numeric_limits<double>::quiet_NaN();
    }

    inline std::string GeometryLabel()
    {
        return kUseGradedGeometry ? "graded" : "uniform";
    }

    inline double UniformEMHalfX() { return 0.5 * (kFrontHalfX + kMidHalfX); }
    inline double UniformEMHalfY() { return 0.5 * (kFrontHalfY + kMidHalfY); }
    inline double UniformHadHalfX() { return 0.5 * (kMidHalfX + kBackHalfX); }
    inline double UniformHadHalfY() { return 0.5 * (kMidHalfY + kBackHalfY); }

    inline bool IsLayer3VolumeName(const G4String& name)
    {
        return (name == "B10Sheet1" || name == "Li6Converter" || name == "B10Sheet2");
    }

    inline bool IsActiveVolumeName(const G4String& name)
    {
        return (name == "EM" || name.find("HadScint_") == 0 || IsLayer3VolumeName(name));
    }

    inline int HadScintIndexFromName(const G4String& name)
    {
        if (name.find("HadScint_") != 0) return -1;
        return std::stoi(std::string(name).substr(9));
    }

    struct DepthSlice
    {
        double x1 = 0.0;
        double x2 = 0.0;
        double y1 = 0.0;
        double y2 = 0.0;
        double zCenter = 0.0;
        double halfZ = 0.0;
    };

    inline double Lerp(double a, double b, double t)
    {
        return a + (b - a) * t;
    }

    inline DepthSlice MakeSlice(double zFront,
        double zBack,
        double totalFrontZ,
        double totalBackZ,
        double halfXFront,
        double halfXBack,
        double halfYFront,
        double halfYBack)
    {
        const double t1 = (zFront - totalFrontZ) / (totalBackZ - totalFrontZ);
        const double t2 = (zBack - totalFrontZ) / (totalBackZ - totalFrontZ);

        DepthSlice s;
        s.x1 = Lerp(halfXFront, halfXBack, t1);
        s.x2 = Lerp(halfXFront, halfXBack, t2);
        s.y1 = Lerp(halfYFront, halfYBack, t1);
        s.y2 = Lerp(halfYFront, halfYBack, t2);
        s.zCenter = 0.5 * (zFront + zBack);
        s.halfZ = 0.5 * (zBack - zFront);
        return s;
    }

    inline double ExpectedResolutionPercentFromTerm(double termPercent, double energyMeV)
    {
        const double eGeV = energyMeV / 1000.0;
        if (eGeV <= 0.0) return SafeNaN();
        return termPercent / std::sqrt(eGeV);
    }

    inline double RelativeImprovementPercent(double measured, double reference)
    {
        if (!std::isfinite(measured) || !std::isfinite(reference) || reference <= 0.0) return SafeNaN();
        return 100.0 * (reference - measured) / reference;
    }
}

class BeamConfig
{
public:
    static BeamConfig& Instance()
    {
        static BeamConfig instance;
        return instance;
    }

    void SetEnergyMeV(double e) { fEnergyMeV = e; }
    double GetEnergyMeV() const { return fEnergyMeV; }

private:
    double fEnergyMeV = 100.0;
};

class CaloSD : public G4VSensitiveDetector
{
public:
    explicit CaloSD(const G4String& name) : G4VSensitiveDetector(name) {}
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

    static double GetLayer3AreaCm2()
    {
        return (2.0 * Config::kBackHalfX / cm) * (2.0 * Config::kBackHalfY / cm);
    }

    G4VPhysicalVolume* Construct() override
    {
        auto* nist = G4NistManager::Instance();

        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* pbwo4 = nist->FindOrBuildMaterial("G4_PbWO4");
        auto* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
        if (!steel) steel = nist->FindOrBuildMaterial("G4_Fe");
        auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

        auto* isoLi6 = new G4Isotope("Li6", 3, 6, 6.015122795 * g / mole);
        auto* isoF19 = new G4Isotope("F19", 9, 19, 18.998403163 * g / mole);

        auto* elLi6 = new G4Element("Lithium6", "Li", 1);
        auto* elF = new G4Element("Fluorine", "F", 1);
        elLi6->AddIsotope(isoLi6, 100.0 * perCent);
        elF->AddIsotope(isoF19, 100.0 * perCent);

        auto* li6f = new G4Material("Li6F", 2.54 * g / cm3, 2);
        li6f->AddElement(elLi6, 1);
        li6f->AddElement(elF, 1);

        auto* isoB10 = new G4Isotope("B10", 5, 10, 10.012937 * g / mole);
        auto* elB10 = new G4Element("Boron10", "B", 1);
        elB10->AddIsotope(isoB10, 100.0 * perCent);

        auto* b10Scint = new G4Material("B10LoadedScint", 1.05 * g / cm3, 2);
        b10Scint->AddMaterial(scint, 1.0 - Config::kB10MassFraction);
        b10Scint->AddElement(elB10, Config::kB10MassFraction);

        auto* solidWorld = new G4Box("World",
            Config::kWorldHalfSize,
            Config::kWorldHalfSize,
            Config::kWorldHalfSize);
        fLogicWorld = new G4LogicalVolume(solidWorld, air, "World");
        auto* physWorld = new G4PVPlacement(nullptr,
            G4ThreeVector(),
            fLogicWorld,
            "World",
            nullptr,
            false,
            0,
            true);

        const double detectorFrontZ = -0.5 * Config::kDetectorDepth;
        const double emFrontZ = detectorFrontZ;
        const double emBackZ = emFrontZ + Config::kEMThickness;
        const double hadFrontZ = emBackZ;
        const double hadBackZ = hadFrontZ + Config::kHadThickness;
        const double layer3FrontZ = hadBackZ;
        const double layer3BackZ = layer3FrontZ + Config::kLayer3Thickness;

        if (Config::kUseGradedGeometry)
        {
            auto* solidEM = new G4Trd("EM",
                Config::kFrontHalfX, Config::kMidHalfX,
                Config::kFrontHalfY, Config::kMidHalfY,
                0.5 * Config::kEMThickness);
            fLogicEM = new G4LogicalVolume(solidEM, pbwo4, "EM");
        }
        else
        {
            auto* solidEM = new G4Box("EM",
                Config::UniformEMHalfX(),
                Config::UniformEMHalfY(),
                0.5 * Config::kEMThickness);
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

        fLogicHadScint.clear();
        fLogicHadScint.reserve(Config::kHadCells);

        for (int i = 0; i < Config::kHadCells; ++i)
        {
            const double cellFront = hadFrontZ + i * (Config::kSteelThickness + Config::kHadScintThickness);
            const double steelFront = cellFront;
            const double steelBack = steelFront + Config::kSteelThickness;
            const double scintFront = steelBack;
            const double scintBack = scintFront + Config::kHadScintThickness;

            const std::string steelName = "HadSteel_" + std::to_string(i);
            const std::string scintName = "HadScint_" + std::to_string(i);

            G4LogicalVolume* logicSteel = nullptr;
            G4LogicalVolume* logicScint = nullptr;
            double steelCenterZ = 0.5 * (steelFront + steelBack);
            double scintCenterZ = 0.5 * (scintFront + scintBack);

            if (Config::kUseGradedGeometry)
            {
                const auto steelSlice = Config::MakeSlice(steelFront, steelBack,
                    hadFrontZ, hadBackZ,
                    Config::kMidHalfX, Config::kBackHalfX,
                    Config::kMidHalfY, Config::kBackHalfY);

                const auto scintSlice = Config::MakeSlice(scintFront, scintBack,
                    hadFrontZ, hadBackZ,
                    Config::kMidHalfX, Config::kBackHalfX,
                    Config::kMidHalfY, Config::kBackHalfY);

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
                    Config::UniformHadHalfX(),
                    Config::UniformHadHalfY(),
                    0.5 * Config::kSteelThickness);
                logicSteel = new G4LogicalVolume(solidSteel, steel, steelName.c_str());

                auto* solidScint = new G4Box(scintName.c_str(),
                    Config::UniformHadHalfX(),
                    Config::UniformHadHalfY(),
                    0.5 * Config::kHadScintThickness);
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

        auto* solidB1 = new G4Box("B10Sheet1",
            Config::kBackHalfX,
            Config::kBackHalfY,
            0.5 * Config::kB10SheetThickness);
        fLogicB10Sheet1 = new G4LogicalVolume(solidB1, b10Scint, "B10Sheet1");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, 0.5 * (layer3FrontZ + layer3FrontZ + Config::kB10SheetThickness)),
            fLogicB10Sheet1,
            "B10Sheet1",
            fLogicWorld,
            false,
            0,
            true);

        const double li6Front = layer3FrontZ + Config::kB10SheetThickness;
        auto* solidLi6 = new G4Box("Li6Converter",
            Config::kBackHalfX,
            Config::kBackHalfY,
            0.5 * Config::kLi6Thickness);
        fLogicLi6 = new G4LogicalVolume(solidLi6, li6f, "Li6Converter");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, li6Front + 0.5 * Config::kLi6Thickness),
            fLogicLi6,
            "Li6Converter",
            fLogicWorld,
            false,
            0,
            true);

        const double b2Front = li6Front + Config::kLi6Thickness;
        auto* solidB2 = new G4Box("B10Sheet2",
            Config::kBackHalfX,
            Config::kBackHalfY,
            0.5 * Config::kB10SheetThickness);
        fLogicB10Sheet2 = new G4LogicalVolume(solidB2, b10Scint, "B10Sheet2");
        new G4PVPlacement(nullptr,
            G4ThreeVector(0.0, 0.0, b2Front + 0.5 * Config::kB10SheetThickness),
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
        for (auto* lv : fLogicHadScint) lv->SetVisAttributes(hadScintVis);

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
    struct RunPointStats
    {
        double energyMeV = 0.0;
        int eventCount = 0;

        double sumRawReco = 0.0;
        double sumRawReco2 = 0.0;

        double sumEMEdep = 0.0;
        double sumHadEdep = 0.0;
        double sumLayer3Opt = 0.0;

        double sumFlux = 0.0;
        double sumFlux2 = 0.0;

        int totalCaptures = 0;
        int totalLayer3Entries = 0;
    };

    EventAction()
    {
        fEventOut.open(Config::kEventCsvFile, std::ios::out);
        fRunOut.open(Config::kRunCsvFile, std::ios::out);

        if (!fEventOut.is_open() || !fRunOut.is_open())
        {
            G4Exception("EventAction::EventAction()", "FileOpenError", FatalException, "Could not open CSV output.");
        }

        fEventOut << std::fixed << std::setprecision(6);
        fRunOut << std::fixed << std::setprecision(6);

        fEventOut
            << "geometry,beam_energy_MeV,event_id,edep_em_MeV,em_detected_pe,raw_em_reco_MeV,"
            << "edep_had_total_MeV,edep_b10_sheet1_MeV,edep_li6_MeV,edep_b10_sheet2_MeV,"
            << "edep_layer3_optical_MeV,layer3_entries,unique_layer3_tracks,flux_n_per_cm2_per_s,"
            << "li6_captures,b10_1_captures,b10_2_captures,total_captures\n";

        fRunOut
            << "geometry,beam_energy_MeV,event_count,mean_raw_reco_MeV,sigma_raw_reco_MeV,resolution_percent,"
            << "calibration_factor_to_beam,expected_12_over_sqrtE_percent,reference_13p64_over_sqrtE_percent,"
            << "mean_em_edep_MeV,mean_had_edep_MeV,mean_layer3_optical_MeV,mean_flux_n_per_cm2_per_s,rms_flux_n_per_cm2_per_s,"
            << "total_layer3_entries,total_captures\n";
    }

    ~EventAction() override
    {
        if (fEventOut.is_open()) fEventOut.close();
        if (fRunOut.is_open()) fRunOut.close();
    }

    void BeginRunPoint(double energyMeV)
    {
        fRunStats = RunPointStats{};
        fRunStats.energyMeV = energyMeV;
    }

    void EndRunPoint()
    {
        if (fRunStats.eventCount <= 0) return;

        const double mean = fRunStats.sumRawReco / fRunStats.eventCount;
        const double variance = (fRunStats.sumRawReco2 / fRunStats.eventCount) - mean * mean;
        const double sigma = (variance > 0.0) ? std::sqrt(variance) : 0.0;
        const double resolutionPercent = (mean > 0.0) ? 100.0 * sigma / mean : Config::SafeNaN();

        const double calibrationFactor = (mean > 0.0) ? (fRunStats.energyMeV / mean) : Config::SafeNaN();

        const double avgFlux = fRunStats.sumFlux / fRunStats.eventCount;
        const double fluxVariance = (fRunStats.sumFlux2 / fRunStats.eventCount) - avgFlux * avgFlux;
        const double fluxRMS = (fluxVariance > 0.0) ? std::sqrt(fluxVariance) : 0.0;

        const double expected12 = Config::ExpectedResolutionPercentFromTerm(Config::kTargetGradedTermPercent, fRunStats.energyMeV);
        const double expected1364 = Config::ExpectedResolutionPercentFromTerm(Config::kReferenceUniformTermPercent, fRunStats.energyMeV);

        fRunOut
            << Config::GeometryLabel() << ','
            << fRunStats.energyMeV << ','
            << fRunStats.eventCount << ','
            << mean << ','
            << sigma << ','
            << resolutionPercent << ','
            << calibrationFactor << ','
            << expected12 << ','
            << expected1364 << ','
            << (fRunStats.sumEMEdep / fRunStats.eventCount) << ','
            << (fRunStats.sumHadEdep / fRunStats.eventCount) << ','
            << (fRunStats.sumLayer3Opt / fRunStats.eventCount) << ','
            << avgFlux << ','
            << fluxRMS << ','
            << fRunStats.totalLayer3Entries << ','
            << fRunStats.totalCaptures
            << '\n';

        fScanEnergiesGeV.push_back(fRunStats.energyMeV / 1000.0);
        fScanResolutionsPercent.push_back(resolutionPercent);
    }

    void FinalizeFit()
    {
        std::ofstream fitOut(Config::kFitCsvFile, std::ios::out);
        if (!fitOut.is_open())
        {
            G4Exception("EventAction::FinalizeFit()", "FileOpenError", FatalException, "Could not open fit CSV.");
        }

        fitOut << std::fixed << std::setprecision(6);
        fitOut << "geometry,fitted_stochastic_term_percent,reference_uniform_term_percent,relative_improvement_vs_13p64_percent\n";

        if (fScanEnergiesGeV.size() < 2)
        {
            fitOut << Config::GeometryLabel() << ",nan," << Config::kReferenceUniformTermPercent << ",nan\n";
            return;
        }

        double sumX2 = 0.0;
        double sumXY = 0.0;

        for (size_t i = 0; i < fScanEnergiesGeV.size(); ++i)
        {
            const double eGeV = fScanEnergiesGeV[i];
            const double y = fScanResolutionsPercent[i];
            if (eGeV <= 0.0 || !std::isfinite(y)) continue;

            const double x = 1.0 / std::sqrt(eGeV);
            sumX2 += x * x;
            sumXY += x * y;
        }

        const double fittedA = (sumX2 > 0.0) ? (sumXY / sumX2) : Config::SafeNaN();
        const double improvement = Config::RelativeImprovementPercent(fittedA, Config::kReferenceUniformTermPercent);

        fitOut
            << Config::GeometryLabel() << ','
            << fittedA << ','
            << Config::kReferenceUniformTermPercent << ','
            << improvement
            << '\n';
    }

    void BeginOfEventAction(const G4Event* event) override
    {
        fCurrentEventID = event ? event->GetEventID() : -1;

        fEdepEMMeV = 0.0;
        fRawRecoMeV = 0.0;
        fDetectedPE = 0.0;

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
        const double meanPE = std::max(0.0, fEdepEMMeV * Config::kPbwo4DetectedPEPerMeV);
        fDetectedPE = (meanPE > 0.0) ? CLHEP::RandPoisson::shoot(meanPE) : 0.0;

        double recoMeV = (Config::kPbwo4DetectedPEPerMeV > 0.0)
            ? (fDetectedPE / Config::kPbwo4DetectedPEPerMeV)
            : 0.0;

        if (Config::kEMElectronicNoiseMeV > 0.0)
        {
            recoMeV += CLHEP::RandGauss::shoot(0.0, Config::kEMElectronicNoiseMeV);
        }
        fRawRecoMeV = std::max(0.0, recoMeV);

        const double edepHadTotal = fEdepHadEarlyMeV + fEdepHadMidMeV + fEdepHadLateMeV;
        const double edepLayer3Opt = fEdepB10Sheet1MeV + fEdepB10Sheet2MeV;

        const double estimatedEntriesPerSpill = static_cast<double>(fLayer3EntryCount) * Config::kParticlesPerSpill;
        const double fluxPerCm2PerS =
            (DetectorConstruction::GetLayer3AreaCm2() > 0.0 && (Config::kSpillDuration / s) > 0.0)
            ? (estimatedEntriesPerSpill / (DetectorConstruction::GetLayer3AreaCm2() * (Config::kSpillDuration / s)))
            : 0.0;

        const int totalCaptures = fLi6CaptureCount + fB10Sheet1CaptureCount + fB10Sheet2CaptureCount;

        ++fRunStats.eventCount;
        fRunStats.sumRawReco += fRawRecoMeV;
        fRunStats.sumRawReco2 += fRawRecoMeV * fRawRecoMeV;
        fRunStats.sumEMEdep += fEdepEMMeV;
        fRunStats.sumHadEdep += edepHadTotal;
        fRunStats.sumLayer3Opt += edepLayer3Opt;
        fRunStats.sumFlux += fluxPerCm2PerS;
        fRunStats.sumFlux2 += fluxPerCm2PerS * fluxPerCm2PerS;
        fRunStats.totalCaptures += totalCaptures;
        fRunStats.totalLayer3Entries += fLayer3EntryCount;

        fEventOut
            << Config::GeometryLabel() << ','
            << BeamConfig::Instance().GetEnergyMeV() << ','
            << fCurrentEventID << ','
            << fEdepEMMeV << ','
            << fDetectedPE << ','
            << fRawRecoMeV << ','
            << edepHadTotal << ','
            << fEdepB10Sheet1MeV << ','
            << fEdepLi6MeV << ','
            << fEdepB10Sheet2MeV << ','
            << edepLayer3Opt << ','
            << fLayer3EntryCount << ','
            << static_cast<int>(fLayer3TrackIDs.size()) << ','
            << fluxPerCm2PerS << ','
            << fLi6CaptureCount << ','
            << fB10Sheet1CaptureCount << ','
            << fB10Sheet2CaptureCount << ','
            << totalCaptures
            << '\n';
    }

    void AccumulateVisibleDeposit(const G4String& volumeName, double edepMeV)
    {
        if (edepMeV <= 0.0) return;

        if (volumeName == "EM")
        {
            fEdepEMMeV += edepMeV;
            return;
        }

        if (volumeName.find("HadScint_") == 0)
        {
            const int idx = Config::HadScintIndexFromName(volumeName);
            if (idx >= 0 && idx < 3) fEdepHadEarlyMeV += edepMeV;
            else if (idx >= 3 && idx < 7) fEdepHadMidMeV += edepMeV;
            else fEdepHadLateMeV += edepMeV;
            return;
        }

        if (volumeName == "B10Sheet1") fEdepB10Sheet1MeV += edepMeV;
        else if (volumeName == "Li6Converter") fEdepLi6MeV += edepMeV;
        else if (volumeName == "B10Sheet2") fEdepB10Sheet2MeV += edepMeV;
    }

    void RecordLayer3Entry(int trackID)
    {
        ++fLayer3EntryCount;
        fLayer3TrackIDs.insert(trackID);
    }

    void RecordCapture(const G4String& volumeName)
    {
        if (volumeName == "Li6Converter") ++fLi6CaptureCount;
        else if (volumeName == "B10Sheet1") ++fB10Sheet1CaptureCount;
        else if (volumeName == "B10Sheet2") ++fB10Sheet2CaptureCount;
    }

private:
    std::ofstream fEventOut;
    std::ofstream fRunOut;

    RunPointStats fRunStats;
    std::vector<double> fScanEnergiesGeV;
    std::vector<double> fScanResolutionsPercent;

    int fCurrentEventID = -1;

    double fEdepEMMeV = 0.0;
    double fRawRecoMeV = 0.0;
    double fDetectedPE = 0.0;

    double fEdepHadEarlyMeV = 0.0;
    double fEdepHadMidMeV = 0.0;
    double fEdepHadLateMeV = 0.0;

    double fEdepB10Sheet1MeV = 0.0;
    double fEdepLi6MeV = 0.0;
    double fEdepB10Sheet2MeV = 0.0;

    int fLayer3EntryCount = 0;
    std::set<int> fLayer3TrackIDs;

    int fLi6CaptureCount = 0;
    int fB10Sheet1CaptureCount = 0;
    int fB10Sheet2CaptureCount = 0;
};

class RunAction : public G4UserRunAction
{
public:
    explicit RunAction(EventAction* eventAction) : fEventAction(eventAction) {}

    void BeginOfRunAction(const G4Run*) override
    {
        if (fEventAction)
        {
            fEventAction->BeginRunPoint(BeamConfig::Instance().GetEnergyMeV());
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
        ApplyBeam();
    }

    ~PrimaryGenerator() override
    {
        delete fGun;
    }

    void ApplyBeam()
    {
        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(Config::kBeamParticleName);
        if (!particle)
        {
            G4Exception("PrimaryGenerator::ApplyBeam()", "Beam001", FatalException, "Beam particle not found.");
        }

        fGun->SetParticleDefinition(particle);
        fGun->SetParticleEnergy(BeamConfig::Instance().GetEnergyMeV() * MeV);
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
    explicit SteppingAction(EventAction* eventAction) : fEventAction(eventAction) {}

    void UserSteppingAction(const G4Step* step) override
    {
        if (!step || !fEventAction) return;

        const auto* track = step->GetTrack();
        const auto* pre = step->GetPreStepPoint();
        const auto* post = step->GetPostStepPoint();

        if (!track || !pre || !post) return;

        const auto* particle = track->GetParticleDefinition();
        const bool isNeutron = (particle && particle->GetParticleName() == "neutron");

        const auto* preVol = pre->GetPhysicalVolume();
        const auto* postVol = post->GetPhysicalVolume();

        const double edepMeV = step->GetTotalEnergyDeposit() / MeV;

        if (preVol && Config::IsActiveVolumeName(preVol->GetName()))
        {
            fEventAction->AccumulateVisibleDeposit(preVol->GetName(), edepMeV);
        }

        const bool enteredLayer3 =
            isNeutron &&
            postVol &&
            Config::IsLayer3VolumeName(postVol->GetName()) &&
            post->GetStepStatus() == fGeomBoundary &&
            !(preVol && Config::IsLayer3VolumeName(preVol->GetName()));

        if (enteredLayer3)
        {
            fEventAction->RecordLayer3Entry(track->GetTrackID());
        }

        const auto* proc = post->GetProcessDefinedStep();
        const bool isCapture = isNeutron && proc && proc->GetProcessName() == "nCapture";

        if (isCapture && preVol && Config::IsLayer3VolumeName(preVol->GetName()))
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
    ActionInitialization(PrimaryGenerator*& genPtr, EventAction*& evtPtr)
        : fGenPtr(genPtr), fEvtPtr(evtPtr) {
    }

    void Build() const override
    {
        auto* generator = new PrimaryGenerator();
        auto* eventAction = new EventAction();

        fGenPtr = generator;
        fEvtPtr = eventAction;

        SetUserAction(generator);
        SetUserAction(eventAction);
        SetUserAction(new RunAction(eventAction));
        SetUserAction(new SteppingAction(eventAction));
    }

private:
    PrimaryGenerator*& fGenPtr;
    EventAction*& fEvtPtr;
};

int main(int argc, char** argv)
{
    auto* runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
    runManager->SetUserInitialization(new DetectorConstruction());

    auto* physics = new FTFP_BERT_HP();
    if (Config::kUseEMOption4)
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
        G4Exception("main", "InitError", FatalException, "User actions not initialized.");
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

    for (int i = 0; i < Config::kNumScanEnergies; ++i)
    {
        const double energyMeV = Config::kScanEnergiesMeV[i];
        BeamConfig::Instance().SetEnergyMeV(energyMeV);
        primaryGenerator->ApplyBeam();

        G4cout << "\n=== geometry=" << Config::GeometryLabel()
            << " | beam=" << Config::kBeamParticleName
            << " | E=" << energyMeV << " MeV"
            << " | events=" << Config::kEventsPerEnergy
            << " ===" << G4endl;

        runManager->BeamOn(Config::kEventsPerEnergy);
    }

    eventAction->FinalizeFit();

    if (argc == 1)
    {
        auto* visManager = new G4VisExecutive();
        visManager->Initialize();

        auto* ui = new G4UIExecutive(argc, argv);

        uiManager->ApplyCommand("/vis/open OGL");
        uiManager->ApplyCommand("/vis/viewer/set/style surface");
        uiManager->ApplyCommand("/vis/drawVolume");
        uiManager->ApplyCommand("/vis/viewer/set/hiddenEdge 1");
        uiManager->ApplyCommand("/vis/scene/add/axes 0 0 0 20 cm");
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