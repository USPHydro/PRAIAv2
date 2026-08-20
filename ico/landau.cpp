#include <iostream>
#include <fstream>

#define _USE_MATH_DEFINES
#include <math.h>
#include <vector>
#include <string>
#include <cmath>
using namespace std;

/*
	HYDRO MODULE
*/

class Data1{
	public:
	double t, zt, y;
	Data1(double t_, double zt_, double y_){
		t = t_;
		zt = zt_;
		y = y_;
	}
};

class Data2{
	public:
	double t;
	vector<double> zt, y, x;
	Data2(double t_){
		t = t_;
	}
};

class FOPoints{
	public:
	//double t;
	vector<double> t, z, y;
	vector<double> t2, z2, y2;
	FOPoints(){
	}
};

class Icos{
	public:
	double 	g = 16.+21./2.*3.,
			C = g*pow((3.14),2.)/90.*pow(45./(2.*pow((3.14),2.)*g),4./3.),
			B = 2*pow(3.14,2.)*g/45.,
			D = g*pow(3.14,2.)/90.,
			cs = 1/sqrt(3.);
			
	double	r_nuc = 6.38;	
			
	double	l0 = 1., 
			tf = 10.,
			dt = 0.05,
			yf = 4,
			dy = 0.001;
			
	double 	e0 = 1., //GeV
			s0,
			T0,
			Tfo = 0.20; //GeV

	double error = 0.001;
	Icos(){	
		e0 = e0*5.;
		s0 = pow(e0/3./C,3./4.);
		T0 = pow(e0/3./D,1./4.);
		Tfo = Tfo*5;
		cout<<to_string(Tfo/T0)<<endl;
	};		
};

class Functions{
	public:
	double l;

	double f(double y, double zt){
		double 	a = exp(2*zt)*cyl_bessel_il(0, sqrt(zt*zt  - y*y/3)),
				b = 0;
				
		if(isnan(a)) return 0;
		else return a;
		
	};
	
	double chi(double y, double zt){
		double chi_ = 0.;
		double 	x0 = y/sqrt(3.),
				xf = -zt,
				n = 100.,
				dx = (xf - x0)/n;
		double x = x0;		
		for(int i = 1; i < int(n); i++){
			double 	f_i =  f(y, x),
					f_j = f(y, x+dx);
			if(isnan(f_i)) cout<<". "<<i<<endl;
			chi_ += (f_i + f_j)*dx/2;
			x += dx;
		}
		return -l*sqrt(3.)*exp(zt)*chi_;
	};
	
	double delchidzt(double y, double zt){
		
		double 	a = chi(y, zt),
				b = a+ l*sqrt(3.)*exp(-zt)*cyl_bessel_il(0., sqrt(zt*zt  - y*y/3));
		
		if(isnan(b)) return  a;
		else return b;
		
		//if(isnan(a)) cout<<"SUZUKINHO "<<(zt*zt  - y*y/3)<<endl;
		
		
		//return a + l*sqrt(3.)*exp(-zt)*cyl_bessel_il(0., sqrt(zt*zt  - y*y/3));
	};
	
	double f2(double y, double zt, int i){
		double 	a = exp(2*zt)*cyl_bessel_il(1., sqrt(zt*zt  - y*y/3.))/sqrt(zt*zt  - y*y/3.),
				b = (1./2.)*exp(2*zt);
		
		if(isnan(a)){
			 return b;
			
		} else {
			return a;
		}
	};
	
	double delchidy(double y, double zt){
		double integral = 0.;
		double 	x0 = y/sqrt(3.),
				xf = -zt,
				n = 100.,
				dx = (xf - x0)/n;
		double x = x0;		
		//cout<<"que "<<integral<<endl;
		for(int i = 1; i < int(n); i++){
			double 	f_i =  f2(y, x, i),
					f_j = f2(y, x+dx, i);
			//if(isnan(f_j)) cout<<". "<<i<<endl;
			
			integral += (f_i + f_j)*dx/2;
			
			x += dx;
		}
		//double result = l*exp(zt + 2.*y/sqrt(3.)) + l*y*exp(zt)*integral/sqrt(3.);
		//cout<<"que "<<integral<<endl;
		return l*exp(zt + 2.*y/sqrt(3.)) + l*y*exp(zt)*integral/sqrt(3.);
	};
	
	double t(double y, double zt){
		double	A = exp(-zt),
				B = delchidzt(y,zt),
				C = delchidy(y,zt);
		
		if(isnan(A) || isnan(B) || isnan(C)){
		cout<<"A: "<<A<<endl;
		cout<<"B: "<<B<<endl;
		cout<<"C: "<<C<<endl;
		}
		return A*(B*cosh(y) - C*sinh(y));
	}; 
	
	double x(double y, double zt){return exp(-zt)*(delchidzt(y,zt)*sinh(y) - delchidy(y,zt)*cosh(y));}; 
		
	double del2chidztdy(double y, double zt){
		
		if(zt*zt  - y*y/3. == 0.){cout<<"calo"<<endl; return - exp(-zt)*l*y*(1./2.)+ delchidy(y, zt);}
		else { return - exp(-zt)*l*y*cyl_bessel_il(1., sqrt(zt*zt  - y*y/3.))/sqrt(3)/sqrt(zt*zt  - y*y/3.) + delchidy(y, zt);}
	};
	
	double del2chidzt2(double y, double zt){
		if(zt*zt  - y*y/3. == 0.) return sqrt(3)*exp(-zt)*l*zt*(1./2.)+ chi(y, zt);
		else {
			double 	E = sqrt(3)*exp(-zt)*l*zt,
					F = cyl_bessel_il(1., sqrt(zt*zt  - y*y/3.))/sqrt(zt*zt  - y*y/3.),
					G = chi(y, zt);
			if(isnan(E) || isnan(F) || isnan(G)){
			cout<<"E: "<<E<<endl;
			cout<<"F: "<<F<<endl;
			cout<<"G: "<<G<<endl;
			
			}
			
			return E*F+ G;
			
		}
	};
	
	double deltdelzt(double y, double zt){
		
		//cout<<"DIF: "<<(zt*zt  - y*y/3.)<<endl;
		
		double	A = t(y, zt),
				B = del2chidzt2(y,zt),
				C = del2chidztdy(y,zt),
				D = exp(-zt);
				
		if(isnan(A) || isnan(B) || isnan(C) || isnan(D)){
		cout<<"A: "<<A<<endl;
		cout<<"B: "<<B<<endl;
		cout<<"C: "<<C<<endl;
		cout<<"D: "<<D<<endl;
		}
		
		return -A + D*(B*cosh(y) - C*sinh(y));
		
		};
	
	Functions(double l_){l = l_;};
};

class Solutions{
	public:
	Icos *icos;
	Functions *func;
	//vector<Data1*> data1;
	vector<Data2*> data2;
		
	Solutions(){
		icos = new Icos();
		func = new Functions(icos->l0);
	}
		
	void exportData(){
		//cout<<"DATA SIZE"<<data2.size()<<endl;
		for(int i = 0; i < data2.size(); i++){
			cout<<"Time "<<data2[i]->t<<"step "<<i<<endl;
			ofstream outfile("analdata/data"+to_string(int(i*10))+".dat");
			outfile<<"t \t z \t v \t s \t e \t p \t T"<<endl;
			//outfile<<"t \t x \t y \t zt"<<endl;
			for(int j = 0; j < data2[i]->y.size(); j++){
			if(data2[i]->x[j]+icos->l0 >= 0.){

			double	t = data2[i]->t,
						y = data2[i]->y[j],
						zt = data2[i]->zt[j],
						T = exp(zt),
						e = exp(4.*zt),
						s = exp(3.*zt),//*icos->s0,
						p = e/3.,
						v = tanh(y),
						d = s/sqrt(1-v*v);
				outfile<<to_string(t/icos->l0);
				outfile<<" \t ";
				outfile<<to_string((data2[i]->x[j]+icos->l0)/icos->l0);
				outfile<<" \t ";
				outfile<<to_string(y);
				outfile<<" \t ";
				outfile<<to_string(s);
				outfile<<" \t ";
				outfile<<to_string(e);
				outfile<<" \t ";
				outfile<<to_string(p);
				outfile<<" \t ";
				outfile<<to_string(T);
				if(j != data2[i]->y.size() -1) outfile<<endl;				
			}
			}
			outfile.close();
		}
	};
	
	void organizeData(){
		double _x, _y, _zt;
		for(int k = 0; k<data2.size(); k++){
			for(int i = 0; i<data2[k]->x.size(); i++) {
				for(int j = i+1; j<data2[k]->x.size(); j++) {
					if(data2[k]->x[j] > data2[k]->x[i]) {
						_x = data2[k]->x[i];
						_y = data2[k]->y[i];
						_zt = data2[k]->zt[i];
					
						data2[k]->x[i] = data2[k]->x[j];
						data2[k]->y[i] = data2[k]->y[j];
						data2[k]->zt[i] = data2[k]->zt[j];
					
						data2[k]->x[j] = _x;
						data2[k]->y[j] = _y;
						data2[k]->zt[j] = _zt;					
					}
				}
			}
		}
	}

	void evolve(){	
		int j = 0;
		double zt = 0;
		for(double t = 0.; t <= 10.1/*icos->tf + icos->dt*/; t += icos->dt){ 	
			data2.push_back(new Data2(t));
			cout<<"Time "<<data2[j]->t<<endl;
			zt = -(1./2.)*log(t*icos->cs/icos->l0);
			
			for(double y = 0; y <= icos->yf; y += icos->dy){
				
				if (t >= icos->l0/icos->cs &&  -zt/icos->cs >= y){
					//cout<<"."<<endl;
					double f = 0, df = 0;
					do{
						f = t - func->t(y, zt);
						df = -func->deltdelzt(y, zt);
						//cout<<" dif "<<(zt*zt  - y*y/3.)<<endl;
						if(isnan(f)) cout<<"CUZAO f "<<endl;
						if(isnan(df))  cout<<"CUZAO df"<<endl;
						//else 
						zt -= f/df;
						if((zt*zt  - y*y/3.) < 0) break;
					}while(fabs(f/df) >= icos->error);	
					//ztof = zt;
					data2[j]->y.push_back(y);	
					data2[j]->zt.push_back(zt);	
					data2[j]->x.push_back(func->x(y, zt));	
				} else if(-zt/icos->cs <= y) {
					double ztofe = -icos->cs*y;
					data2[j]->y.push_back(y);	
					data2[j]->zt.push_back(ztofe);	
					data2[j]->x.push_back((tanh(-ztofe/icos->cs) - icos->cs)/(1-tanh(-ztofe/icos->cs)*icos->cs)*t);
				}

			}
		
			j++;
		}
	};
};

class FreezeOut{
	public:
	Icos *icos;
	Functions *function;
	FOPoints *fopoints;
	FOPoints *fopoints2;
	double ztfo;
	
	FreezeOut(Icos *icos_, Functions* function_){
		icos = icos_;
		ztfo = log(icos->Tfo/icos->T0);
		function = function_;
		fopoints = new FOPoints();
		fopoints2 = new FOPoints();
	}
	
	FreezeOut(){
		icos = new Icos();
		ztfo = log(icos->Tfo/icos->T0);
		function = new Functions(icos->l0);
		fopoints = new FOPoints();
	}
	
	void computeSurface(){
		cout<<"T "<<icos->T0/5.<<endl;
		cout<<"Tfo "<<icos->Tfo/5.<<endl;
		double y_connect = -ztfo/icos->cs; 
		double t_connect = function->t(y_connect,ztfo);

		double dy = y_connect/1000;
		
		for(double y = 0.; y<=y_connect+dy; y+=dy){
			if(-ztfo/icos->cs >= y){
				double t = function->t(y,ztfo);
				double z = function->x(y,ztfo)+icos->l0;
				fopoints->z.push_back(z);
				fopoints->t.push_back(t);
				fopoints->y.push_back(y);
				if(z!= 0.){
					fopoints->z.push_back(-z);
					fopoints->t.push_back(t);
					fopoints->y.push_back(-y);
				}
			} else break;
		}
		
		cout<<"E"<<endl;
		cout<<"Tempo "<<t_connect<<endl;
		cout<<"Y "<<y_connect<<endl;
		
		double dt = t_connect/1000;
		
		for(double t_ = 0; t_ <= t_connect; t_+= dt){
			double x_ = (tanh(y_connect) - icos->cs)/(1-tanh(y_connect)*icos->cs)*t_;
			double z_ = x_ +icos->l0;
			//cout<<"G"<<endl;
			fopoints->z2.push_back(z_);
			fopoints->t2.push_back(t_);
			fopoints->y2.push_back(y_connect);
			//cout<<"H "<<z_<<endl;
			if(z_ != 0.){
				fopoints->z2.push_back(-z_);
				fopoints->t2.push_back(t_);
				fopoints->y2.push_back(-y_connect);
			}
		}
		//cout<<"size1 "<<fopoints->z2.size()<<endl;
		//cout<<"size2 "<<fopoints->t2.size()<<endl;
		//cout<<"size2 "<<fopoints->y2.size()<<endl;
		cout<<"F"<<endl;
	}
	
	void organizeData(){
		double _z,  _t, _y;
		for(int i = 0; i<fopoints->z.size(); i++) {
			for(int j = i+1; j<fopoints->z.size(); j++) {
				if(fopoints->y[j] < fopoints->y[i]) {
					_z = fopoints->z[i];
					_t = fopoints->t[i];
					_y = fopoints->y[i];
				
					fopoints->z[i] = fopoints->z[j];
					fopoints->t[i] = fopoints->t[j];
					fopoints->y[i] = fopoints->y[j];
					
					fopoints->z[j] = _z;
					fopoints->t[j] = _t;	
					fopoints->y[j] = _y;	
				}
			}
		}
		
		for(int i = 0; i<fopoints->z2.size(); i++) {
			for(int j = i+1; j<fopoints->z2.size(); j++) {
				if(fopoints->z2[j] < fopoints->z2[i]) {
					_z = fopoints->z2[i];
					_t = fopoints->t2[i];
					_y = fopoints->y2[i];
				
					fopoints->z2[i] = fopoints->z2[j];
					fopoints->t2[i] = fopoints->t2[j];
					fopoints->y2[i] = fopoints->y2[j];
					
					fopoints->z2[j] = _z;
					fopoints->t2[j] = _t;	
					fopoints->y2[j] = _y;	
				}
			}
		}
	}
	
	void exportData(){
		ofstream outfile("analdata\\fodatak.dat");
		outfile<<"t \t z \t y"<<endl;
		for(int i = 0; i < fopoints->t.size(); i++){
			outfile<<to_string(fopoints->t[i]/icos->l0);
			outfile<<" \t ";
			outfile<<to_string((fopoints->z[i])/icos->l0);
			outfile<<" \t ";
			outfile<<to_string(fopoints->y[i]);
			if(i != fopoints->t.size() -1) outfile<<endl;	
		}
		outfile.close();
		ofstream outfile2("analdata\\fodatar.dat");
		outfile2<<"t \t z \t y"<<endl;
		for(int i = 0; i < fopoints->t2.size(); i++){
			outfile2<<to_string(fopoints->t2[i]/icos->l0);
			//cout<<to_string(fopoints->t2[i]/icos->l0);
			outfile2<<" \t ";
			//cout<<" \t ";
			outfile2<<to_string((fopoints->z2[i])/icos->l0);
			//cout<<to_string((fopoints->z2[i])/icos->l0);
			outfile2<<" \t ";
			//cout<<" \t ";
			outfile2<<to_string(fopoints->y2[i]);
			//cout<<to_string(fopoints->y2[i]);
			if(i != fopoints->t2.size() -1) outfile2<<endl;	
			//if(i != fopoints->t2.size() -1) cout<<endl;	
		}
		outfile2.close();
	}
	
	
};

class Distributions{
	public:
	FreezeOut *fo;
	Functions *function;
	Icos *icos;
	double ztfo;
	double m;
	
	Distributions(Icos* icos_, Functions* function_){
		icos = icos_;
		function = function_;
		fo = new FreezeOut(icos, function);
		fo->computeSurface();
		fo->organizeData();
		m = icos->Tfo;
		ztfo = log(icos->Tfo/icos->T0);
	}
	
	double tau(int i, double Y){
		double a = icos->Tfo/cosh(fo->fopoints->y[i] - Y);
		return (icos->g/pow(2.*3.141529,3.))*a*exp(-m/a)*(2*a*a +2*a*m+m*m);
	}
	
	double dtaudy(int i, double Y){
		double 	a = icos->Tfo/cosh(fo->fopoints->y[i] - Y);
		return -(icos->g/pow(2.*3.141529,3.))*exp(-m/a)*(m*m*m + 3*a*(m*m + 2*a*(m+a)))*tanh(fo->fopoints->y[i]-Y);
	}
	
	double integrand(int i, double Y){return dtaudy(i, Y)*((fo->fopoints->z[i])*cosh(Y)-fo->fopoints->t[i]*sinh(Y));}
	
	double dndy(double Y){
		double 	tau_i = tau(0,Y),
				tau_f = tau(fo->fopoints->y.size()-1,Y),
				z_i = fo->fopoints->z[0],
				z_f = fo->fopoints->z[fo->fopoints->y.size()-1],				
				t_i = fo->fopoints->t[0],
				t_f = fo->fopoints->t[fo->fopoints->y.size()-1],
				dndy_ = (tau_f*(z_f*cosh(Y)-t_f*sinh(Y)))-(tau_i*(z_i*cosh(Y)-t_i*sinh(Y)));
		cout<<"points: "<<to_string(fo->fopoints->y.size()-1)<<endl;
		for(int i = 0; i<fo->fopoints->y.size()-1; i++){
			double 	integrand_i = integrand(i, Y),
					integrand_j = integrand(i+1, Y);
			dndy_-= (integrand_i + integrand_j)*(fo->fopoints->y[i+1]-fo->fopoints->y[i])/2;
		}
		return pow(3.141529*icos->r_nuc,2.)*dndy_;		
	}
	
	void exportdndy(){
		ofstream outfile("analdata/dndY.dat");
		outfile<<"Y \t dndy"<<endl;
		double y_ =6, y = -y_, dy = 2*y_/100;
		do{
			outfile<<to_string(y)<<"\t"<<to_string(dndy(y))<<endl;
			y += dy;
			cout<<"."<<endl;
		}while(y <= y_+dy);
		outfile.close();
	}
	
	
	
	
};







int main(int argc, char** argv){
	system("cls");
	Icos* icos = new Icos(); 
	/*Distributions* dist = new Distributions(icos, new Functions(icos->l0));
	dist->exportdndy();*/
	
	
	
	
	/*FreezeOut *fo = new FreezeOut();
	fo->computeSurface();

	cout<<"A"<<endl;
	fo->organizeData();
	cout<<"B"<<endl;
	fo->exportData();*/
	
	Solutions *sol = new Solutions();
	sol->evolve();
	sol->organizeData();
	sol->exportData();
	
	/*ofstream outfile("analdata\\data0.dat");
	outfile<<"x \t I0 \t I1"<<endl;
	for(double x = 0; x <= 10; x += 0.005){
	outfile<<to_string(x)<<"\t"<<to_string(cyl_bessel_il(0., x))<<"\t"<<to_string(cyl_bessel_il(1., x))<<endl;
		
	}
	outfile.close();*/
	

	cout<<"END"<<endl;
	return 0;
}
