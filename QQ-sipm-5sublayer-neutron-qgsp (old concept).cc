// QQ-sipm-5sublayer-neutron-qgsp.cc — axial dose comparison in a layered cylindrical gel phantom
// beams: e- 2/4/6 GeV and proton 150 MeV

#include "G4RunManager.hh"
#include "G4Run.hh"
#include "G4Event.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserSteppingAction.hh"

#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4UnitsTable.hh"

#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"

#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"

#include "G4Step.hh"
#include "G4ThreeVector.hh"
#include "G4UImanager.hh"
#include "G4PhysListFactory.hh"
#include "G4VModularPhysicsList.hh"
#include "G4Exception.hh"
#include "Randomize.hh"
#include "G4ios.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace
{
    struct Scenario
    {
        std::string particleName;   // "e-" or "proton"
        G4double energy = 0.0;      // Geant4 energy units
        G4int nEvents = 20000;
        G4double degraderThickness = 0.0; // water-equivalent thickness upstream
        G4double beamSigma = 0.5 * mm;    // Gaussian pencil-beam sigma
        std::vector<G4double> targetDosesGy = { 10.0, 20.0, 30.0, 50.0 };

        std::string Tag() const
        {
            std::ostringstream os;
            os << (particleName == "proton" ? "proton" : "electron") << "_";
            if (energy >= GeV)
            {
                os << std::fixed
                    << std::setprecision((std::fmod(energy / GeV, 1.0) == 0.0) ? 0 : 2)
                    << (energy / GeV) << "GeV";
            }
            else
            {
                os << std::fixed
                    << std::setprecision((std::fmod(energy / MeV, 1.0) == 0.0) ? 0 : 2)
                    << (energy / MeV) << "MeV";
            }
            if (degraderThickness > 0.0)
            {
                os << "_deg" << std::fixed << std::setprecision(0) << (degraderThickness / mm) << "mm";
            }
            return os.str();
        }
    };

    struct ResultSummary
    {
        std::string tag;
        std::string particleName;
        G4double energyMeV = 0.0;
        G4int nEvents = 0;
        G4double degraderMm = 0.0;

        G4double totalGelDosePerPrimaryGy = 0.0;
        G4double meanCoreDosePerPrimaryGy = 0.0;
        G4double meanShellDosePerPrimaryGy = 0.0;

        G4double peakTotalDosePerPrimaryGy = 0.0;
        G4double peakCoreDosePerPrimaryGy = 0.0;
        G4double peakDepthMm = 0.0;
        G4double halfMaxWidthMm = 0.0;

        G4double meanCoreDeltaTKPerPrimary = 0.0;
        G4double peakCoreDeltaTKPerPrimary = 0.0;
    };

    std::vector<ResultSummary> gAllResults;

    inline std::string Lower(std::string s)
    {
        for (char& c : s)
            c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        return s;
    }

    inline G4double ParseEnergyUnit(const std::string& unit)
    {
        const auto u = Lower(unit);
        if (u == "ev")  return eV;
        if (u == "kev") return keV;
        if (u == "mev") return MeV;
        if (u == "gev") return GeV;
        throw std::runtime_error("Unsupported energy unit. Use eV, keV, MeV, or GeV.");
    }

    inline std::string HumanEnergy(G4double energy)
    {
        std::ostringstream os;
        if (energy >= GeV)
            os << std::fixed << std::setprecision(3) << energy / GeV << " GeV";
        else
            os << std::fixed << std::setprecision(3) << energy / MeV << " MeV";
        return os.str();
    }

    inline G4double EstimateHalfMaxWidth(const std::vector<G4double>& y, G4double dx)
    {
        if (y.empty()) return 0.0;
        const auto maxIt = std::max_element(y.begin(), y.end());
        if (maxIt == y.end() || *maxIt <= 0.0) return 0.0;

        const G4double half = 0.5 * (*maxIt);
        size_t left = static_cast<size_t>(std::distance(y.begin(), maxIt));
        size_t right = left;
        while (left > 0 && y[left] >= half) --left;
        while (right + 1 < y.size() && y[right] >= half) ++right;

        return (right > left ? (right - left) * dx : dx);
    }

    class DetectorConstruction final : public G4VUserDetectorConstruction
    {
    public:
        explicit DetectorConstruction(const Scenario& scenario)
            : fScenario(scenario)
        {
        }

        G4VPhysicalVolume* Construct() override
        {
            DefineMaterials();

            auto* nist = G4NistManager::Instance();
            auto* air = nist->FindOrBuildMaterial("G4_AIR");
            auto* polycarbonate = nist->FindOrBuildMaterial("G4_POLYCARBONATE");

            const G4double worldXY = 200.0 * mm;
            const G4double worldZ = 500.0 * mm;

            auto* worldSolid = new G4Box("WorldSolid", worldXY, worldXY, worldZ);
            auto* worldLV = new G4LogicalVolume(worldSolid, air, "WorldLV");
            auto* worldPV = new G4PVPlacement(nullptr, G4ThreeVector(), worldLV, "WorldPV", nullptr, false, 0, true);

            if (fScenario.degraderThickness > 0.0)
            {
                auto* degraderSolid = new G4Box("DegraderSolid", 30.0 * mm, 30.0 * mm, 0.5 * fScenario.degraderThickness);
                auto* degraderLV = new G4LogicalVolume(degraderSolid, fInnerCoreMaterial, "DegraderLV");

                const G4double z = -GetPhantomHalfZ() - 20.0 * mm - 0.5 * fScenario.degraderThickness;
                new G4PVPlacement(nullptr, G4ThreeVector(0, 0, z), degraderLV, "DegraderPV", worldLV, false, 0, true);
            }

            auto* shellSolid = new G4Tubs("ShellSolid", 0.0, fShellOuterRadius, 0.5 * fPhantomLength, 0.0, twopi);
            auto* shellLV = new G4LogicalVolume(shellSolid, fOuterShellMaterial, "ShellLV");
            new G4PVPlacement(nullptr, G4ThreeVector(), shellLV, "ShellPV", worldLV, false, 0, true);

            auto* coreSolid = new G4Tubs("CoreSolid", 0.0, fCoreRadius, 0.5 * fPhantomLength, 0.0, twopi);
            auto* coreLV = new G4LogicalVolume(coreSolid, fInnerCoreMaterial, "CoreLV");
            new G4PVPlacement(nullptr, G4ThreeVector(), coreLV, "CorePV", shellLV, false, 0, true);

            auto* wallSolid = new G4Tubs(
                "TubeWallSolid",
                fShellOuterRadius,
                fShellOuterRadius + fTubeWall,
                0.5 * fPhantomLength,
                0.0,
                twopi);
            auto* wallLV = new G4LogicalVolume(wallSolid, polycarbonate, "TubeWallLV");
            new G4PVPlacement(nullptr, G4ThreeVector(), wallLV, "TubeWallPV", worldLV, false, 0, true);

            auto* capSolid = new G4Tubs("CapSolid", 0.0, fShellOuterRadius + fTubeWall, 0.5 * fCapThickness, 0.0, twopi);
            auto* capLV = new G4LogicalVolume(capSolid, polycarbonate, "CapLV");
            new G4PVPlacement(
                nullptr,
                G4ThreeVector(0, 0, +0.5 * fPhantomLength + 0.5 * fCapThickness),
                capLV,
                "FrontCapPV",
                worldLV,
                false,
                0,
                true);
            new G4PVPlacement(
                nullptr,
                G4ThreeVector(0, 0, -0.5 * fPhantomLength - 0.5 * fCapThickness),
                capLV,
                "BackCapPV",
                worldLV,
                false,
                1,
                true);

            return worldPV;
        }

        G4double GetPhantomLength() const { return fPhantomLength; }
        G4double GetPhantomHalfZ() const { return 0.5 * fPhantomLength; }
        G4double GetCoreRadius() const { return fCoreRadius; }
        G4double GetShellOuterRadius() const { return fShellOuterRadius; }
        G4double GetTubeWall() const { return fTubeWall; }
        G4double GetCapThickness() const { return fCapThickness; }

        G4double GetCoreDensity() const { return fInnerCoreMaterial->GetDensity(); }
        G4double GetShellDensity() const { return fOuterShellMaterial->GetDensity(); }

        G4double GetCoreMass() const
        {
            return fInnerCoreMaterial->GetDensity() * (pi * fCoreRadius * fCoreRadius * fPhantomLength);
        }

        G4double GetShellMass() const
        {
            const G4double area = pi * (fShellOuterRadius * fShellOuterRadius - fCoreRadius * fCoreRadius);
            return fOuterShellMaterial->GetDensity() * (area * fPhantomLength);
        }

    private:
        void DefineMaterials()
        {
            auto* nist = G4NistManager::Instance();

            auto* H = nist->FindOrBuildElement("H");
            auto* C = nist->FindOrBuildElement("C");
            auto* N = nist->FindOrBuildElement("N");
            auto* O = nist->FindOrBuildElement("O");

            auto* water = nist->FindOrBuildMaterial("G4_WATER");

            auto* agar = new G4Material("Agar", 1.64 * g / cm3, 3);
            agar->AddElement(C, 12);
            agar->AddElement(H, 18);
            agar->AddElement(O, 9);

            auto* pva = new G4Material("PVA", 1.19 * g / cm3, 3);
            pva->AddElement(C, 2);
            pva->AddElement(H, 4);
            pva->AddElement(O, 1);

            fInnerCoreMaterial = new G4Material("InnerGelCore", 1.02 * g / cm3, 3);
            fInnerCoreMaterial->AddMaterial(water, 0.86);
            fInnerCoreMaterial->AddMaterial(pva, 0.10);
            fInnerCoreMaterial->AddMaterial(agar, 0.04);

            auto* canola = new G4Material("CanolaOilApprox", 0.92 * g / cm3, 3);
            canola->AddElement(C, 57);
            canola->AddElement(H, 104);
            canola->AddElement(O, 6);

            auto* gelatin = new G4Material("GelatinApprox", 1.35 * g / cm3, 4);
            gelatin->AddElement(C, 102);
            gelatin->AddElement(H, 151);
            gelatin->AddElement(N, 31);
            gelatin->AddElement(O, 39);

            auto* surfactant = new G4Material("SurfactantApprox", 0.95 * g / cm3, 3);
            surfactant->AddElement(C, 12);
            surfactant->AddElement(H, 26);
            surfactant->AddElement(O, 1);

            fOuterShellMaterial = new G4Material("OuterInsulationShell", 0.96 * g / cm3, 3);
            fOuterShellMaterial->AddMaterial(canola, 0.845);
            fOuterShellMaterial->AddMaterial(gelatin, 0.150);
            fOuterShellMaterial->AddMaterial(surfactant, 0.005);
        }

    private:
        Scenario fScenario;

        G4Material* fInnerCoreMaterial = nullptr;
        G4Material* fOuterShellMaterial = nullptr;

        const G4double fCoreRadius = 15.0 * mm;
        const G4double fShellOuterRadius = 25.0 * mm;
        const G4double fPhantomLength = 100.0 * mm;
        const G4double fTubeWall = 1.0 * mm;
        const G4double fCapThickness = 1.0 * mm;
    };

    class PrimaryGeneratorAction final : public G4VUserPrimaryGeneratorAction
    {
    public:
        PrimaryGeneratorAction(const Scenario& scenario, const DetectorConstruction* detector)
            : fScenario(scenario), fDetector(detector)
        {
            fGun = std::make_unique<G4ParticleGun>(1);

            auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(fScenario.particleName);
            if (!particle)
            {
                G4Exception(
                    "PrimaryGeneratorAction",
                    "BadParticle",
                    FatalException,
                    ("Unknown particle: " + fScenario.particleName).c_str());
            }

            fGun->SetParticleDefinition(particle);
            fGun->SetParticleEnergy(fScenario.energy);
            fGun->SetParticleMomentumDirection(G4ThreeVector(0, 0, 1));
        }

        void GeneratePrimaries(G4Event* event) override
        {
            const G4double sigma = fScenario.beamSigma;
            const G4double x = G4RandGauss::shoot(0.0, sigma);
            const G4double y = G4RandGauss::shoot(0.0, sigma);

            G4double sourceZ = -fDetector->GetPhantomHalfZ() - fDetector->GetCapThickness() - 10.0 * mm;
            if (fScenario.degraderThickness > 0.0)
            {
                sourceZ -= (fScenario.degraderThickness + 10.0 * mm);
            }

            fGun->SetParticlePosition(G4ThreeVector(x, y, sourceZ));
            fGun->GeneratePrimaryVertex(event);
        }

    private:
        Scenario fScenario;
        const DetectorConstruction* fDetector = nullptr;
        std::unique_ptr<G4ParticleGun> fGun;
    };

    class RunAction final : public G4UserRunAction
    {
    public:
        RunAction(const Scenario& scenario, const DetectorConstruction* detector)
            : fScenario(scenario), fDetector(detector)
        {
            fNBins = 250;
            fCoreEdep.assign(fNBins, 0.0);
            fShellEdep.assign(fNBins, 0.0);
        }

        void BeginOfRunAction(const G4Run*) override
        {
            std::fill(fCoreEdep.begin(), fCoreEdep.end(), 0.0);
            std::fill(fShellEdep.begin(), fShellEdep.end(), 0.0);
            fCoreTotalEdep = 0.0;
            fShellTotalEdep = 0.0;
        }

        void AddCoreEdep(G4double z, G4double edep)
        {
            fCoreTotalEdep += edep;
            Fill(z, edep, fCoreEdep);
        }

        void AddShellEdep(G4double z, G4double edep)
        {
            fShellTotalEdep += edep;
            Fill(z, edep, fShellEdep);
        }

        void EndOfRunAction(const G4Run*) override
        {
            const G4double dz = fDetector->GetPhantomLength() / static_cast<G4double>(fNBins);

            const G4double coreSliceMass =
                fDetector->GetCoreDensity() * (pi * std::pow(fDetector->GetCoreRadius(), 2) * dz);

            const G4double shellSliceMass =
                fDetector->GetShellDensity() *
                (pi * (std::pow(fDetector->GetShellOuterRadius(), 2) - std::pow(fDetector->GetCoreRadius(), 2)) * dz);

            const G4double totalGelMass = fDetector->GetCoreMass() + fDetector->GetShellMass();
            const G4double coreMass = fDetector->GetCoreMass();
            const G4double shellMass = fDetector->GetShellMass();

            std::vector<G4double> totalDosePerPrimary(fNBins, 0.0);
            std::vector<G4double> coreDosePerPrimary(fNBins, 0.0);
            std::vector<G4double> shellDosePerPrimary(fNBins, 0.0);

            const G4double totalSliceMass = coreSliceMass + shellSliceMass;

            for (G4int i = 0; i < fNBins; ++i)
            {
                const G4double coreDose = (coreSliceMass > 0.0)
                    ? (fCoreEdep[i] / joule) / (coreSliceMass / kg)
                    : 0.0;
                const G4double shellDose = (shellSliceMass > 0.0)
                    ? (fShellEdep[i] / joule) / (shellSliceMass / kg)
                    : 0.0;
                const G4double totalDose = (totalSliceMass > 0.0)
                    ? ((fCoreEdep[i] + fShellEdep[i]) / joule) / (totalSliceMass / kg)
                    : 0.0;

                coreDosePerPrimary[i] = coreDose / fScenario.nEvents;
                shellDosePerPrimary[i] = shellDose / fScenario.nEvents;
                totalDosePerPrimary[i] = totalDose / fScenario.nEvents;
            }

            const auto peakTotalIt = std::max_element(totalDosePerPrimary.begin(), totalDosePerPrimary.end());
            const auto peakCoreIt = std::max_element(coreDosePerPrimary.begin(), coreDosePerPrimary.end());

            const size_t peakIndex = static_cast<size_t>(std::distance(totalDosePerPrimary.begin(), peakTotalIt));
            const G4double z0 = -0.5 * fDetector->GetPhantomLength();

            const G4double totalGelDosePerPrimary =
                (totalGelMass > 0.0)
                ? (((fCoreTotalEdep + fShellTotalEdep) / joule) / (totalGelMass / kg)) / fScenario.nEvents
                : 0.0;

            const G4double meanCoreDosePerPrimary =
                (coreMass > 0.0)
                ? ((fCoreTotalEdep / joule) / (coreMass / kg)) / fScenario.nEvents
                : 0.0;

            const G4double meanShellDosePerPrimary =
                (shellMass > 0.0)
                ? ((fShellTotalEdep / joule) / (shellMass / kg)) / fScenario.nEvents
                : 0.0;

            const G4double cpCore = 3800.0; // J / (kg K)
            const G4double meanCoreDeltaTKPerPrimary = meanCoreDosePerPrimary / cpCore;
            const G4double peakCoreDosePerPrimary = (peakCoreIt != coreDosePerPrimary.end()) ? *peakCoreIt : 0.0;
            const G4double peakCoreDeltaTKPerPrimary = peakCoreDosePerPrimary / cpCore;

            WriteDepthDoseCSV(dz, totalDosePerPrimary, coreDosePerPrimary, shellDosePerPrimary);
            WriteDoseScalingCSV(meanCoreDosePerPrimary, peakCoreDosePerPrimary);
            WriteSummaryTXT(
                totalGelDosePerPrimary,
                meanCoreDosePerPrimary,
                meanShellDosePerPrimary,
                peakIndex,
                (peakTotalIt != totalDosePerPrimary.end()) ? *peakTotalIt : 0.0,
                peakCoreDosePerPrimary,
                EstimateHalfMaxWidth(totalDosePerPrimary, dz),
                meanCoreDeltaTKPerPrimary,
                peakCoreDeltaTKPerPrimary);

            ResultSummary result;
            result.tag = fScenario.Tag();
            result.particleName = fScenario.particleName;
            result.energyMeV = fScenario.energy / MeV;
            result.nEvents = fScenario.nEvents;
            result.degraderMm = fScenario.degraderThickness / mm;
            result.totalGelDosePerPrimaryGy = totalGelDosePerPrimary;
            result.meanCoreDosePerPrimaryGy = meanCoreDosePerPrimary;
            result.meanShellDosePerPrimaryGy = meanShellDosePerPrimary;
            result.peakTotalDosePerPrimaryGy = (peakTotalIt != totalDosePerPrimary.end()) ? *peakTotalIt : 0.0;
            result.peakCoreDosePerPrimaryGy = peakCoreDosePerPrimary;
            result.peakDepthMm = (z0 + (peakIndex + 0.5) * dz) / mm;
            result.halfMaxWidthMm = EstimateHalfMaxWidth(totalDosePerPrimary, dz) / mm;
            result.meanCoreDeltaTKPerPrimary = meanCoreDeltaTKPerPrimary;
            result.peakCoreDeltaTKPerPrimary = peakCoreDeltaTKPerPrimary;

            gAllResults.push_back(result);

            G4cout << "\n=== Completed scenario: " << fScenario.Tag() << " ===\n"
                << "Particle: " << fScenario.particleName << ", energy: " << HumanEnergy(fScenario.energy)
                << ", events: " << fScenario.nEvents << "\n"
                << "Mean core dose per primary: " << meanCoreDosePerPrimary << " Gy\n"
                << "Peak total dose per primary bin: " << result.peakTotalDosePerPrimaryGy << " Gy\n"
                << "Peak depth: " << result.peakDepthMm << " mm\n"
                << "Half-max width: " << result.halfMaxWidthMm << " mm\n"
                << "Mean core DeltaT per primary: " << result.meanCoreDeltaTKPerPrimary << " K\n"
                << "Peak core DeltaT per primary: " << result.peakCoreDeltaTKPerPrimary << " K\n"
                << "Files: " << fScenario.Tag() << "_depth_dose.csv, "
                << fScenario.Tag() << "_dose_scaling.csv, "
                << fScenario.Tag() << "_summary.txt\n"
                << G4endl;
        }

    private:
        void Fill(G4double z, G4double edep, std::vector<G4double>& bins)
        {
            const G4double zMin = -0.5 * fDetector->GetPhantomLength();
            const G4double zMax = +0.5 * fDetector->GetPhantomLength();
            if (z < zMin || z >= zMax) return;

            const G4double frac = (z - zMin) / (zMax - zMin);
            const auto idx = static_cast<G4int>(std::floor(frac * fNBins));
            if (idx >= 0 && idx < fNBins)
                bins[static_cast<size_t>(idx)] += edep;
        }

        void WriteDepthDoseCSV(
            G4double dz,
            const std::vector<G4double>& totalDosePerPrimary,
            const std::vector<G4double>& coreDosePerPrimary,
            const std::vector<G4double>& shellDosePerPrimary) const
        {
            std::ofstream out(fScenario.Tag() + "_depth_dose.csv");
            out << "bin,z_mm,total_dose_Gy_per_primary,core_dose_Gy_per_primary,shell_dose_Gy_per_primary,"
                "total_deltaT_K_per_primary,core_deltaT_K_per_primary,shell_deltaT_K_per_primary\n";

            const G4double cpCore = 3800.0;
            const G4double cpShell = 3800.0;

            const G4double zMin = -0.5 * fDetector->GetPhantomLength();
            for (G4int i = 0; i < fNBins; ++i)
            {
                const G4double z = zMin + (i + 0.5) * dz;
                out << i << ","
                    << (z / mm) << ","
                    << totalDosePerPrimary[static_cast<size_t>(i)] << ","
                    << coreDosePerPrimary[static_cast<size_t>(i)] << ","
                    << shellDosePerPrimary[static_cast<size_t>(i)] << ","
                    << totalDosePerPrimary[static_cast<size_t>(i)] / cpCore << ","
                    << coreDosePerPrimary[static_cast<size_t>(i)] / cpCore << ","
                    << shellDosePerPrimary[static_cast<size_t>(i)] / cpShell
                    << "\n";
            }
        }

        void WriteDoseScalingCSV(G4double meanCoreDosePerPrimary, G4double peakCoreDosePerPrimary) const
        {
            std::ofstream out(fScenario.Tag() + "_dose_scaling.csv");
            out << "target_dose_Gy,estimated_primaries_for_mean_core_dose,estimated_primaries_for_peak_core_bin\n";
            for (const auto targetGy : fScenario.targetDosesGy)
            {
                const double nMean = (meanCoreDosePerPrimary > 0.0) ? targetGy / meanCoreDosePerPrimary : 0.0;
                const double nPeak = (peakCoreDosePerPrimary > 0.0) ? targetGy / peakCoreDosePerPrimary : 0.0;
                out << targetGy << "," << nMean << "," << nPeak << "\n";
            }
        }

        void WriteSummaryTXT(
            G4double totalGelDosePerPrimary,
            G4double meanCoreDosePerPrimary,
            G4double meanShellDosePerPrimary,
            size_t peakIndex,
            G4double peakTotalDosePerPrimary,
            G4double peakCoreDosePerPrimary,
            G4double halfMaxWidth,
            G4double meanCoreDeltaTKPerPrimary,
            G4double peakCoreDeltaTKPerPrimary) const
        {
            std::ofstream out(fScenario.Tag() + "_summary.txt");
            const G4double dz = fDetector->GetPhantomLength() / static_cast<G4double>(fNBins);
            const G4double peakDepth = -0.5 * fDetector->GetPhantomLength() + (peakIndex + 0.5) * dz;

            out << "Scenario: " << fScenario.Tag() << "\n";
            out << "Particle: " << fScenario.particleName << "\n";
            out << "Energy: " << HumanEnergy(fScenario.energy) << "\n";
            out << "Events: " << fScenario.nEvents << "\n";
            out << "Degrader thickness [mm]: " << (fScenario.degraderThickness / mm) << "\n\n";

            out << "Geometry\n";
            out << "  Core radius [mm]: " << (fDetector->GetCoreRadius() / mm) << "\n";
            out << "  Outer radius [mm]: " << (fDetector->GetShellOuterRadius() / mm) << "\n";
            out << "  Phantom length [mm]: " << (fDetector->GetPhantomLength() / mm) << "\n\n";

            out << "Dose per primary\n";
            out << "  Total gel mean dose [Gy/primary]: " << totalGelDosePerPrimary << "\n";
            out << "  Core mean dose [Gy/primary]: " << meanCoreDosePerPrimary << "\n";
            out << "  Shell mean dose [Gy/primary]: " << meanShellDosePerPrimary << "\n";
            out << "  Peak total-bin dose [Gy/primary]: " << peakTotalDosePerPrimary << "\n";
            out << "  Peak core-bin dose [Gy/primary]: " << peakCoreDosePerPrimary << "\n";
            out << "  Peak depth [mm]: " << (peakDepth / mm) << "\n";
            out << "  Half-maximum width [mm]: " << (halfMaxWidth / mm) << "\n\n";

            out << "Immediate adiabatic temperature-rise estimate (DeltaT = Dose / cp, cp_core = 3800 J/kg/K)\n";
            out << "  Mean core DeltaT [K/primary]: " << meanCoreDeltaTKPerPrimary << "\n";
            out << "  Peak core-bin DeltaT [K/primary]: " << peakCoreDeltaTKPerPrimary << "\n\n";

            out << "Interpretation\n";
            out << "  - Compare peak depth and half-maximum width across scenarios.\n";
            out << "  - A sharper, deeper localized peak indicates proton Bragg-peak behavior.\n";
            out << "  - A broader profile indicates more spread-out electron energy deposition.\n";
            out << "  - Dose scaling is linear; use the companion CSV to estimate primaries for 10/20/30/50 Gy.\n";
        }

    private:
        Scenario fScenario;
        const DetectorConstruction* fDetector = nullptr;

        G4int fNBins = 250;
        std::vector<G4double> fCoreEdep;
        std::vector<G4double> fShellEdep;
        G4double fCoreTotalEdep = 0.0;
        G4double fShellTotalEdep = 0.0;
    };

    class SteppingAction final : public G4UserSteppingAction
    {
    public:
        explicit SteppingAction(RunAction* runAction)
            : fRunAction(runAction)
        {
        }

        void UserSteppingAction(const G4Step* step) override
        {
            const G4double edep = step->GetTotalEnergyDeposit();
            if (edep <= 0.0) return;

            const auto* prePoint = step->GetPreStepPoint();
            if (!prePoint) return;

            const auto* volume = prePoint->GetTouchableHandle()->GetVolume();
            if (!volume) return;

            const auto& volumeName = volume->GetName();
            const G4double z = 0.5 * (step->GetPreStepPoint()->GetPosition().z() +
                step->GetPostStepPoint()->GetPosition().z());

            if (volumeName == "CorePV")
            {
                fRunAction->AddCoreEdep(z, edep);
            }
            else if (volumeName == "ShellPV")
            {
                fRunAction->AddShellEdep(z, edep);
            }
        }

    private:
        RunAction* fRunAction = nullptr;
    };

    class ActionInitialization final : public G4VUserActionInitialization
    {
    public:
        ActionInitialization(const Scenario& scenario, const DetectorConstruction* detector)
            : fScenario(scenario), fDetector(detector)
        {
        }

        void Build() const override
        {
            SetUserAction(new PrimaryGeneratorAction(fScenario, fDetector));

            auto* runAction = new RunAction(fScenario, fDetector);
            SetUserAction(runAction);
            SetUserAction(new SteppingAction(runAction));
        }

    private:
        Scenario fScenario;
        const DetectorConstruction* fDetector = nullptr;
    };

    void WriteComparisonCSV()
    {
        if (gAllResults.empty()) return;

        std::ofstream out("all_scenarios_comparison.csv");
        out << "tag,particle,energy_MeV,events,degrader_mm,total_gel_dose_Gy_per_primary,"
            "mean_core_dose_Gy_per_primary,mean_shell_dose_Gy_per_primary,"
            "peak_total_dose_Gy_per_primary,peak_core_dose_Gy_per_primary,"
            "peak_depth_mm,half_max_width_mm,mean_core_deltaT_K_per_primary,"
            "peak_core_deltaT_K_per_primary\n";

        for (const auto& r : gAllResults)
        {
            out << r.tag << ","
                << r.particleName << ","
                << r.energyMeV << ","
                << r.nEvents << ","
                << r.degraderMm << ","
                << r.totalGelDosePerPrimaryGy << ","
                << r.meanCoreDosePerPrimaryGy << ","
                << r.meanShellDosePerPrimaryGy << ","
                << r.peakTotalDosePerPrimaryGy << ","
                << r.peakCoreDosePerPrimaryGy << ","
                << r.peakDepthMm << ","
                << r.halfMaxWidthMm << ","
                << r.meanCoreDeltaTKPerPrimary << ","
                << r.peakCoreDeltaTKPerPrimary << "\n";
        }
    }

    void RunScenario(const Scenario& scenario)
    {
        G4cout << "\n--- Running scenario: " << scenario.Tag() << " ---\n"
            << "Particle: " << scenario.particleName
            << ", energy: " << HumanEnergy(scenario.energy)
            << ", events: " << scenario.nEvents
            << ", degrader: " << scenario.degraderThickness / mm << " mm\n"
            << G4endl;

        auto* runManager = new G4RunManager();

        auto* detector = new DetectorConstruction(scenario);
        runManager->SetUserInitialization(detector);

        G4PhysListFactory physFactory;
        auto* physics = physFactory.GetReferencePhysList("FTFP_BERT_EMZ");
        if (!physics)
        {
            G4Exception("RunScenario", "PhysicsList", FatalException, "Failed to create FTFP_BERT_EMZ physics list.");
        }
        runManager->SetUserInitialization(physics);

        runManager->SetUserInitialization(new ActionInitialization(scenario, detector));
        runManager->Initialize();

        G4UImanager* ui = G4UImanager::GetUIpointer();
        ui->ApplyCommand("/run/verbose 1");
        ui->ApplyCommand("/event/verbose 0");
        ui->ApplyCommand("/tracking/verbose 0");

        runManager->BeamOn(scenario.nEvents);
        delete runManager;
    }

    void PrintUsage(const char* exe)
    {
        G4cout
            << "Usage:\n"
            << "  " << exe << "\n"
            << "      Run the compile-time selected built-in scenario\n\n"
            << "  " << exe << " <scenario_number> [nEvents]\n"
            << "      Run one built-in scenario only\n\n"
            << "  " << exe << " <particle> <energy_value> <energy_unit> <nEvents> [degrader_mm]\n"
            << "      Run one custom scenario\n\n"
            << "Examples:\n"
            << "  " << exe << " 1\n"
            << "  " << exe << " 4 50000\n"
            << "  " << exe << " e- 4 GeV 20000\n"
            << "  " << exe << " proton 150 MeV 20000 70\n"
            << G4endl;
    }

    Scenario MakeScenarioFromArgs(int argc, char** argv)
    {
        if (argc < 5)
        {
            throw std::runtime_error("Not enough arguments for single-scenario mode.");
        }

        Scenario s;
        const auto particle = Lower(argv[1]);

        if (particle == "e-" || particle == "electron" || particle == "e")
            s.particleName = "e-";
        else if (particle == "proton" || particle == "p")
            s.particleName = "proton";
        else
            throw std::runtime_error("Particle must be e-, electron, e, proton, or p.");

        const double energyValue = std::stod(argv[2]);
        const G4double unit = ParseEnergyUnit(argv[3]);
        s.energy = energyValue * unit;
        s.nEvents = std::max(1, std::atoi(argv[4]));
        s.degraderThickness = (argc >= 6) ? std::stod(argv[5]) * mm : 0.0;
        return s;
    }

    std::vector<Scenario> DefaultSweep(int nEvents)
    {
        return {
            Scenario{"e-",     2.0 * GeV,   nEvents,  0.0 * mm, 0.5 * mm, {10.0, 20.0, 30.0, 50.0}},
            Scenario{"e-",     4.0 * GeV,   nEvents,  0.0 * mm, 0.5 * mm, {10.0, 20.0, 30.0, 50.0}},
            Scenario{"e-",     6.0 * GeV,   nEvents,  0.0 * mm, 0.5 * mm, {10.0, 20.0, 30.0, 50.0}},
            Scenario{"proton", 150.0 * MeV, nEvents, 70.0 * mm, 0.5 * mm, {10.0, 20.0, 30.0, 50.0}}
        };
    }

    void PrintScenarioMenu(const std::vector<Scenario>& scenarios, const char* exe)
    {
        G4cout << "Built-in scenarios:\n";

        for (size_t i = 0; i < scenarios.size(); ++i)
        {
            const auto& s = scenarios[i];
            G4cout << "  " << (i + 1) << ") "
                << s.Tag()
                << "  [particle=" << s.particleName
                << ", energy=" << HumanEnergy(s.energy)
                << ", degrader=" << (s.degraderThickness / mm) << " mm]\n";
        }

        G4cout << "\nRun one scenario at a time with:\n"
            << "  " << exe << " <scenario_number> [nEvents]\n"
            << "Example:\n"
            << "  " << exe << " 1\n"
            << "  " << exe << " 4 50000\n";
    }

    bool IsPositiveInteger(const std::string& s)
    {
        return !s.empty() &&
            std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
    }
} // end anonymous namespace

const int SELECT_SCENARIO = 4;   // 1=e-2GeV  2=e-4GeV  3=e-6GeV  4=p-150MeV
const int EVENTS_TO_RUN = 20000; // number of primaries

int main(int argc, char** argv)
{
    try
    {
        if (argc == 1)
        {
            auto scenarios = DefaultSweep(EVENTS_TO_RUN);

            if (SELECT_SCENARIO < 1 || SELECT_SCENARIO > static_cast<int>(scenarios.size()))
            {
                G4cerr << "Invalid SELECT_SCENARIO value. Must be 1-" << scenarios.size() << G4endl;
                return 1;
            }

            Scenario scenario = scenarios[SELECT_SCENARIO - 1];
            scenario.nEvents = EVENTS_TO_RUN;

            G4cout << "Running scenario " << SELECT_SCENARIO << " -> " << scenario.Tag() << G4endl;
            RunScenario(scenario);
            WriteComparisonCSV();

            G4cout << "\nSimulation finished. Results written to CSV files.\n" << G4endl;
            return 0;
        }

        if (argc >= 2 && IsPositiveInteger(argv[1]))
        {
            auto scenarios = DefaultSweep(EVENTS_TO_RUN);
            const int index = std::atoi(argv[1]);
            if (index < 1 || index > static_cast<int>(scenarios.size()))
            {
                G4cerr << "Invalid scenario number. Must be 1-" << scenarios.size() << G4endl;
                PrintScenarioMenu(scenarios, argv[0]);
                return 1;
            }

            Scenario scenario = scenarios[static_cast<size_t>(index - 1)];
            if (argc >= 3)
                scenario.nEvents = std::max(1, std::atoi(argv[2]));

            RunScenario(scenario);
            WriteComparisonCSV();

            G4cout << "\nSimulation finished. Results written to CSV files.\n" << G4endl;
            return 0;
        }

        if (argc >= 5)
        {
            Scenario scenario = MakeScenarioFromArgs(argc, argv);
            RunScenario(scenario);
            WriteComparisonCSV();

            G4cout << "\nSimulation finished. Results written to CSV files.\n" << G4endl;
            return 0;
        }

        PrintUsage(argv[0]);
        return 1;
    }
    catch (const std::exception& ex)
    {
        G4cerr << "Error: " << ex.what() << G4endl;
        return 1;
    }
}
