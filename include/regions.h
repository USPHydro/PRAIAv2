#ifndef REGIONS_
#define REGIONS_

#include <array>
#include <fstream>
#include <string>
#include <vector>

#include "globals.h"
#include "particlesystem.h"

// Integrated quantities over regions of the fluid, written to <data_path>/evolution_regions.dat.
// It only reads the particle system: neither the evolution nor the freeze-out surface depends on it.
//
// To add a quantity: if it needs a new per-particle value, add it to RegionField and fill it in
// loadState; then add one {name, unit} to the list in quantityList and its value, in the same
// position, in integrate.

// Per-particle values. These are what is interpolated to the freeze-out crossing.
enum RegionField{
    R_X, R_Y, R_ETA,
    R_EDV,                      // e*dV, the weight of the averages
    R_TXX, R_TXY, R_TYY,        // T^{ij}*dV
    R_UT,                       // sqrt(ux^2 + uy^2)
    R_W2, R_B2, R_BW,           // |w.w|, |B.B|, -B.w with the total field
    R_KN_BULK, R_RE_BULK, R_KN_SHEAR, R_RE_SHEAR,
    R_TORQUE_X, R_TORQUE_Y, R_TORQUE_Z, R_POWER, R_JOULE,   // already multiplied by dV
    R_NFIELDS
};
typedef std::array<double, R_NFIELDS> RegionState;

enum RegionSelection{
    REGION_ALL,        // every particle
    REGION_ACTIVE,     // sw == 0
    REGION_EMITTED     // active at the initial time; the frozen ones keep the values of the crossing
};

struct Region{
    std::string name;
    RegionSelection selection;
    double eta_max;        // |eta| < eta_max; negative for no cut
    bool field_work;       // also torque, energy given by the field and Joule heating
};

class RegionIntegrals{
    public:
    RegionIntegrals(Globals*, ParticleSystem*);
    void write(double x0);     // one line; call it once per step, starting at the initial time

    private:
    struct Quantity{ std::string name, unit; };

    Globals* globals;
    ParticleSystem* ps;
    std::ofstream file;
    std::vector<Region> regions;
    std::vector<RegionState> current,   // this step
                             kept;      // last step if active, crossing if frozen
    std::vector<char> active_at_start, frozen;
    bool started = false;

    static std::vector<Quantity> quantityList(const Region&);
    void loadState(int, double);
    void updateStates(double);
    std::vector<double> integrate(const Region&) const;
};

#endif // REGIONS_
