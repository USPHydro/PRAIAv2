#ifndef EOS_
#define EOS_

#include <string>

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

};

#endif // EOS_
