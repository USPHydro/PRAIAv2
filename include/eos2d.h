#ifndef EOS_
#define EOS_

#include <memory>
#include <string>

class TableQ5;
class MasslessGas;

// Thermodynamic state with its derivatives, in units of fm. Order of the charges: B, Q, S, 5.
struct EosState{
    double p = 0., s = 0., T = 0., cs2 = 0., xi = 0.,
           mu[4] = {0., 0., 0., 0.};
    double dp_de = 0., dT_de = 0.,
           dmu_de[4] = {0., 0., 0., 0.};
    double dp_dn[4] = {0., 0., 0., 0.},
           dT_dn[4] = {0., 0., 0., 0.},
           dmu_dn[4][4] = {{0., 0., 0., 0.}, {0., 0., 0., 0.}, {0., 0., 0., 0.}, {0., 0., 0., 0.}}; // [a][b] = d mu_a/d n_b

    // eos = 3: parts of n_B and n_Q, and of n_5, that fit in the domain of the table. The state is that of the
    // reduced densities. n_5 is the first to be reduced.
    double fit_BQ = 1., fit_5 = 1.;
};

// d = 0: ideal gas, 1: p(e), 2: p(e, n_B), 3: p(e, n_B, n_Q, n_5) (table of BEST_EOS_Q5),
// 4: massless quarks and gluons with mu_B, mu_Q and mu_5
class EOS{
	public:

	int *e_n, *n_n;
	double *de, *e_min, *e_max;
	double *dn, *n_min, *n_max;
	double **p, **t, **u, **s, **cs2, **xi;

	int d;

	EOS(std::string eos_path, int d_);
	~EOS();

	void getValues(double e_aux, double nb_aux, 
				   double *p_aux, double *s_aux, double *t_aux, double *mu_b_aux,
				   double *delp_de_aux, double *delp_dnb_aux, 
                   double *delt_de_aux, double *delt_dnb_aux,
                   double *delmu_b_de_aux, double *delmu_b_dnb_sux,
                   double *cs2_aux, double *xi_aux);

    // The same with the densities of all charges. d <= 2 only uses n[0].
    void getState(double e, const double (&n)[4], EosState &state);

    // True if the EoS gives mu_B, mu_Q and mu_5 and depends on the three densities
    bool hasAllCharges() const { return d >= 3; }

    // True if the table (d = 3) has an axis for this charge
    bool hasAxis(int charge) const;

    private:
    std::unique_ptr<TableQ5> table;
    std::unique_ptr<MasslessGas> gas;
};

#endif // EOS_
