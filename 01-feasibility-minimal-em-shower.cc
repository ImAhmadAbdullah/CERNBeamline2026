#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Trd.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "FTFP_BERT_HP.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "Randomize.hh"
#include <fstream>
#include <iostream>
#include <algorithm>

namespace Config {
    constexpr bool kUseGradedGeometry = true; // false = uniform control

    constexpr double kEMThickness = 6.0 * cm;
    constexpr int    kHadCells = 10;
    constexpr double kSteelThickness = 1.5 * cm;
    constexpr double kHadScintThickness = 0.5 * cm;

    constexpr double kHadWeight = 4.85;  // e/h compensation weight
    constexpr double kPEPerMeV = 4.5;
    constexpr double kNoiseMeV = 0.5;
}

class BeamConfig {
public:
    static BeamConfig& Instance() { static BeamConfig instance; return instance; }
    void SetEnergy(double e) { fE = e; }
    double GetEnergy() const { return fE; }
private:
    double fE = 500.0;
};

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    G4VPhysicalVolume* Construct() override {
        auto* nist = G4NistManager::Instance();
        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* pbwo4 = nist->FindOrBuildMaterial("G4_PbWO4");
        auto* steel = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
        auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");

        auto* worldS = new G4Box("World", 1 * m, 1 * m, 1 * m);
        auto* worldL = new G4LogicalVolume(worldS, air, "World");

        double zPtr = -20.0 * cm;

        G4VSolid* emS;
        if (Config::kUseGradedGeometry)
            emS = new G4Trd("EM", 2.5 * cm, 3.5 * cm, 2.5 * cm, 3.5 * cm, 0.5 * Config::kEMThickness);
        else
            emS = new G4Box("EM", 3.0 * cm, 3.0 * cm, 0.5 * Config::kEMThickness);

        auto* emL = new G4LogicalVolume(emS, pbwo4, "EM");
        new G4PVPlacement(0, G4ThreeVector(0, 0, zPtr + 0.5 * Config::kEMThickness), emL, "EM", worldL, false, 0);
        zPtr += Config::kEMThickness;

        for (int i = 0; i < Config::kHadCells; i++) {
            auto* stL = new G4LogicalVolume(new G4Box("Steel", 5 * cm, 5 * cm, 0.5 * Config::kSteelThickness), steel, "Steel");
            new G4PVPlacement(0, G4ThreeVector(0, 0, zPtr + 0.5 * Config::kSteelThickness), stL, "SteelP", worldL, false, i);
            zPtr += Config::kSteelThickness;

            auto* scL = new G4LogicalVolume(new G4Box("Sci", 5 * cm, 5 * cm, 0.5 * Config::kHadScintThickness), scint, "SciL");
            new G4PVPlacement(0, G4ThreeVector(0, 0, zPtr + 0.5 * Config::kHadScintThickness), scL, "SciP", worldL, false, i);
            zPtr += Config::kHadScintThickness;
        }

        return new G4PVPlacement(0, G4ThreeVector(), worldL, "WorldP", 0, false, 0);
    }
};

class EventAction : public G4UserEventAction {
public:
    double fEdepEM = 0;
    double fEdepHad = 0;
    std::ofstream fFile;

    EventAction() {
        fFile.open("scan_events.csv", std::ios::app);
    }
    ~EventAction() { if (fFile.is_open()) fFile.close(); }

    void BeginOfEventAction(const G4Event*) override { fEdepEM = 0; fEdepHad = 0; }

    void EndOfEventAction(const G4Event*) override {
        double totalVisible = fEdepEM + (fEdepHad * Config::kHadWeight);
        double meanPE = totalVisible * Config::kPEPerMeV;

        double sampledPE = (meanPE > 0) ? CLHEP::RandPoisson::shoot(meanPE) : 0;
        double recoMeV = sampledPE / Config::kPEPerMeV;

        if (Config::kNoiseMeV > 0) recoMeV += CLHEP::RandGauss::shoot(0, Config::kNoiseMeV);

        fFile << (Config::kUseGradedGeometry ? "graded" : "uniform") << ","
            << BeamConfig::Instance().GetEnergy() << ","
            << std::max(0.0, recoMeV) << "\n";
    }
};

class SteppingAction : public G4UserSteppingAction {
public:
    SteppingAction(EventAction* ea) : fEA(ea) {}
    void UserSteppingAction(const G4Step* step) override {
        auto* vol = step->GetPreStepPoint()->GetPhysicalVolume();
        if (!vol) return;
        G4String name = vol->GetName();
        double edep = step->GetTotalEnergyDeposit() / MeV;

        if (name == "EM") fEA->fEdepEM += edep;
        else if (name == "SciP") fEA->fEdepHad += edep;
    }
private:
    EventAction* fEA;
};

class MyPrimaryGenerator : public G4VUserPrimaryGeneratorAction {
public:
    MyPrimaryGenerator() {
        fParticleGun = new G4ParticleGun(1);
        auto* pt = G4ParticleTable::GetParticleTable();
        fParticleGun->SetParticleDefinition(pt->FindParticle("e-"));
        fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0, 0, 1));
        fParticleGun->SetParticlePosition(G4ThreeVector(0, 0, -25 * cm));
    }
    ~MyPrimaryGenerator() { delete fParticleGun; }
    void GeneratePrimaries(G4Event* anEvent) override {
        fParticleGun->SetParticleEnergy(BeamConfig::Instance().GetEnergy() * MeV);
        fParticleGun->GeneratePrimaryVertex(anEvent);
    }
private:
    G4ParticleGun* fParticleGun;
};

class ActionInit : public G4VUserActionInitialization {
public:
    void BuildForMaster() const override {}
    void Build() const override {
        SetUserAction(new MyPrimaryGenerator());
        auto* ea = new EventAction();
        SetUserAction(ea);
        SetUserAction(new SteppingAction(ea));
    }
};

int main(int argc, char** argv) {
    auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
    rm->SetUserInitialization(new DetectorConstruction());
    auto* phys = new FTFP_BERT_HP();
    phys->ReplacePhysics(new G4EmStandardPhysics_option4());
    rm->SetUserInitialization(phys);
    rm->SetUserInitialization(new ActionInit());
    rm->Initialize();

    double energies[] = { 100, 200, 300, 400, 500 };
    for (double e : energies) {
        BeamConfig::Instance().SetEnergy(e);
        std::cout << "Running Energy: " << e << " MeV" << std::endl;
        rm->BeamOn(5000);
    }

    delete rm;
    return 0;
}