/*#ifndef EOS_
#define EOS_

#include <string>

class EOS{
	public:

	int e_n, n_n;

	double 	de, e_min, e_max;

	double *p, *t, *s, *cs2;


	EOS(std::string eos_path);
	~EOS();


	void getValues(double e, double *p, double *s, double *t, double *cs2);


    // Barionless Gas with Vanishing Barionic Potential

	double getP(double);

	double getS(double);

	double getT(double);

	double getCs2(double);


};

#endif // EOS_*/