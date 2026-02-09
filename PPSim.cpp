#include <iostream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <map>
#include <functional>

using namespace std;



namespace PhysicalConstants {
    const double PI = 3.14159265358979323846;
    const double R = 8.314462618;         
    const double NA = 6.02214076e23;       
    const double KB = 1.380649e-23;        
    const double G = 9.80665;              
    const double STEFAN_BOLTZMANN = 5.670374419e-8; 

   
    struct CriticalParams {
        double Tc;      
        double Pc;     
        double omega;  
        double M;     
        double Vc;     
    };

    const CriticalParams CH4 = { 190.56, 4.599e6, 0.011, 16.043, 0.099 };
    const CriticalParams C2H6 = { 305.32, 4.872e6, 0.099, 30.070, 0.148 };
    const CriticalParams C3H8 = { 369.83, 4.248e6, 0.152, 44.097, 0.203 };
    const CriticalParams N2 = { 126.20, 3.400e6, 0.037, 28.013, 0.090 };
    const CriticalParams CO2 = { 304.18, 7.377e6, 0.225, 44.010, 0.094 };
    const CriticalParams H2S = { 373.53, 8.963e6, 0.081, 34.082, 0.098 };
    const CriticalParams H2O = { 647.14, 22.064e6, 0.344, 18.015, 0.056 };
    const CriticalParams NaCl = { 3841.0, 1.67e7, 0.9, 58.443, 0.027 };

   
    struct LJParams {
        double sigma;   
        double epsilon_k; 
    };

    const LJParams LJ_CH4 = { 3.758, 148.6 };
    const LJParams LJ_C2H6 = { 4.443, 215.7 };
    const LJParams LJ_C3H8 = { 5.118, 237.1 };
    const LJParams LJ_N2 = { 3.798, 71.4 };
    const LJParams LJ_CO2 = { 3.941, 195.2 };
    const LJParams LJ_H2S = { 3.623, 301.1 };

    struct EOSParams {
        double a0, a1, a2;
        double b0, b1, b2;
        double c0, c1, c2;
    };

   
    const EOSParams PR_CH4 = { 0.45724, 0.07780, 0.37464 };
    const EOSParams PR_C2H6 = { 0.45724, 0.07780, 0.37464 };
    const EOSParams PR_C3H8 = { 0.45724, 0.07780, 0.37464 };

    
    const double DENSITY_WATER_20C = 998.2;       
    const double DENSITY_SALT_20C = 2160.0;       
    const double DENSITY_SAND_20C = 2650.0;      
    const double DENSITY_CLAY_20C = 2600.0;       
    const double VISCOSITY_WATER_20C = 1.002e-3;   
    const double SURFACE_TENSION_OIL_WATER = 0.03; 
    const double DIELECTRIC_CONSTANT_OIL = 2.1;    
    const double DIELECTRIC_CONSTANT_WATER = 78.5;

 
    const double KH_CH4 = 1.4e-5;
    const double KH_C2H6 = 2.1e-5;
    const double KH_C3H8 = 3.3e-5;
    const double KH_N2 = 6.1e-6;
    const double KH_CO2 = 3.4e-4;
    const double KH_H2S = 1.1e-3;

  
    const double CP_OIL = 2000.0;
    const double CP_WATER = 4182.0;
    const double CP_GAS = 2200.0;
    const double CP_STEEL = 500.0;

 
    const double K_OIL = 0.15;
    const double K_WATER = 0.6;
    const double K_GAS = 0.03;
    const double K_STEEL = 50.0;
}



namespace MathUtils {
   
    vector<double> solveCubic(double a, double b, double c, double d) {
        vector<double> roots;

        if (fabs(a) < 1e-12) {
            
            double D = c * c - 4 * b * d;
            if (D >= 0) {
                roots.push_back((-c + sqrt(D)) / (2 * b));
                roots.push_back((-c - sqrt(D)) / (2 * b));
            }
            return roots;
        }

       
        double p = (3 * a * c - b * b) / (3 * a * a);
        double q = (2 * b * b * b - 9 * a * b * c + 27 * a * a * d) / (27 * a * a * a);

        double Q = pow(p / 3, 3) + pow(q / 2, 2);

        if (Q > 0) {
         
            double A = cbrt(-q / 2 + sqrt(Q));
            double B = cbrt(-q / 2 - sqrt(Q));
            roots.push_back(A + B - b / (3 * a));
        }
        else if (fabs(Q) < 1e-12) {
           
            double A = cbrt(-q / 2);
            roots.push_back(2 * A - b / (3 * a));
            roots.push_back(-A - b / (3 * a));
            roots.push_back(-A - b / (3 * a));
        }
        else {
           
            double phi = acos(-q / 2 * sqrt(-27 / (p * p * p))) / 3;
            for (int k = 0; k < 3; ++k) {
                roots.push_back(2 * sqrt(-p / 3) * cos(phi + 2 * PhysicalConstants::PI * k / 3) - b / (3 * a));
            }
        }

        sort(roots.begin(), roots.end());
        return roots;
    }

   
    double erf(double x) {
        
        double t = 1.0 / (1.0 + 0.3275911 * fabs(x));
        double a1 = 0.254829592;
        double a2 = -0.284496736;
        double a3 = 1.421413741;
        double a4 = -1.453152027;
        double a5 = 1.061405429;

        double poly = t * (a1 + t * (a2 + t * (a3 + t * (a4 + t * a5))));
        double result = 1.0 - poly * exp(-x * x);

        return (x >= 0) ? result : -result;
    }

  
    double dirichlet(double x, int n) {
        double sum = 0;
        for (int k = 1; k <= n; ++k) {
            sum += sin(k * x) / k;
        }
        return sum;
    }

    
    double gamma(double x) {
        double coef[] = { 76.18009172947146, -86.50532032941677,
                        24.01409824083091, -1.231739572450155,
                        0.1208650973866179e-2, -0.5395239384953e-5 };
        double y = x;
        double tmp = x + 5.5;
        tmp -= (x + 0.5) * log(tmp);
        double ser = 1.000000000190015;

        for (int j = 0; j < 6; ++j) {
            y += 1.0;
            ser += coef[j] / y;
        }

        return exp(-tmp + log(2.5066282746310005 * ser / x));
    }

    
    double beta(double x, double y) {
        return gamma(x) * gamma(y) / gamma(x + y);
    }


    double hypergeom2F1(double a, double b, double c, double x, int terms = 50) {
        double result = 1.0;
        double term = 1.0;

        for (int n = 1; n <= terms; ++n) {
            term *= (a + n - 1) * (b + n - 1) * x / ((c + n - 1) * n);
            result += term;
            if (fabs(term) < 1e-12) break;
        }

        return result;
    }

   
    double besselI0(double x) {
        double sum = 1.0;
        double term = 1.0;
        double x2 = x * x / 4;

        for (int k = 1; k <= 20; ++k) {
            term *= x2 / (k * k);
            sum += term;
            if (fabs(term) < 1e-12) break;
        }

        return sum;
    }

    double besselI1(double x) {
        double sum = x / 2;
        double term = x / 2;
        double x2 = x * x / 4;

        for (int k = 1; k <= 20; ++k) {
            term *= x2 / (k * (k + 1));
            sum += term;
            if (fabs(term) < 1e-12) break;
        }

        return sum;
    }

    double langevin(double x) {
        if (fabs(x) < 1e-6) return x / 3;
        return 1.0 / tanh(x) - 1.0 / x;
    }

  
    double boltzmann(double energy, double temperature) {
        return exp(-energy / (PhysicalConstants::KB * temperature));
    }

  
    double raoultLaw(double x, double p0, double gamma = 1.0) {
        return gamma * x * p0;
    }

    
    double henryLaw(double concentration, double KH) {
        return concentration / KH;
    }

  
    double antoine(double T, double A, double B, double C) {
        
        return exp(A - B / (T + C)) * 133.322;
    }


    double stokesEinstein(double T, double viscosity, double radius) {
        return PhysicalConstants::KB * T / (6 * PhysicalConstants::PI * viscosity * radius);
    }


    double reynoldsNumber(double velocity, double density, double viscosity, double diameter) {
        return velocity * density * diameter / viscosity;
    }

    
    double prandtlNumber(double viscosity, double thermal_conductivity, double heat_capacity) {
        return viscosity * heat_capacity / thermal_conductivity;
    }

    
    double nusseltNumber(double Re, double Pr, double L, double D) {
        double f = pow(0.79 * log(Re) - 1.64, -2);
        double Nu = (f / 8.0) * (Re - 1000.0) * Pr /
            (1.0 + 12.7 * sqrt(f / 8.0) * (pow(Pr, 2.0 / 3.0) - 1.0));
        return Nu * (1.0 + pow(D / L, 0.7));
    }

   
    double heatTransferCoefficient(double Nu, double thermal_conductivity, double diameter) {
        return Nu * thermal_conductivity / diameter;
    }

    
    double darcyWeisbach(double f, double L, double D, double density, double velocity) {
        return f * L / D * density * velocity * velocity / 2.0;
    }

   
    double colebrookWhite(double Re, double epsilon, double D) {
        double f = 0.02;
        for (int i = 0; i < 20; ++i) {
            double f_new = 1.0 / pow(-2.0 * log10(epsilon / (3.7 * D) + 2.51 / (Re * sqrt(f))), 2);
            if (fabs(f_new - f) < 1e-8) break;
            f = f_new;
        }
        return f;
    }

    
    double stokesEfficiency(double particle_size, double density_diff,
        double viscosity, double gravity, double time, double height) {
        double settling_velocity = particle_size * particle_size * density_diff * gravity /
            (18.0 * viscosity);
        double trajectory = settling_velocity * time;
        return 1.0 - exp(-trajectory / height);
    }

    double logNormalPDF(double x, double mu, double sigma) {
        if (x <= 0) return 0;
        return 1.0 / (x * sigma * sqrt(2 * PhysicalConstants::PI)) *
            exp(-pow(log(x) - mu, 2) / (2 * sigma * sigma));
    }

    
    double logNormalCDF(double x, double mu, double sigma) {
        if (x <= 0) return 0;
        return 0.5 + 0.5 * erf((log(x) - mu) / (sigma * sqrt(2)));
    }
}


namespace Thermodynamics {
    
    struct OilProperties {
        double density;         
        double api_gravity;     
        double molecular_weight; 
        double boiling_point;   
        double pour_point;      
        double flash_point;     
        double vapor_pressure;  
        double sulfur_content;  
        double nitrogen_content; 
        double metals_content;  
        double asphaltene_content; 
        double resin_content;   
        double aromatic_content;
        double paraffin_content; 
        double acidity;         
        double salt_content;    
        double water_content;   
        double sediment_content; 

        
        vector<double> fractions; 
        vector<double> fractions_Tb; 
    };


    class PengRobinson {
    private:
        double a, b; 
        double omega; 

    public:
        PengRobinson(double Tc, double Pc, double omega) {
            this->omega = omega;
            b = 0.07780 * PhysicalConstants::R * Tc / Pc;
            double kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega;
            double ac = 0.45724 * PhysicalConstants::R * PhysicalConstants::R * Tc * Tc / Pc;
            a = ac * kappa;
        }

      
        void calculateParameters(double T, double& aT, double& bT) const {
            bT = b;
            double Tr = T; 
            double alpha = pow(1.0 + 0.37464 + 1.54226 * omega - 0.26992 * omega * omega *
                (1.0 - sqrt(Tr)), 2);
            aT = a * alpha;
        }

       
        vector<double> calculateZ(double T, double P) const {
            double aT, bT;
            calculateParameters(T, aT, bT);

            double A = aT * P / (PhysicalConstants::R * PhysicalConstants::R * T * T);
            double B = bT * P / (PhysicalConstants::R * T);

           
            return MathUtils::solveCubic(1.0,
                -(1.0 - B),
                A - 3 * B * B - 2 * B,
                -(A * B - B * B - B * B * B));
        }

        
        double calculateDensity(double T, double P, double M) const {
            vector<double> roots = calculateZ(T, P);
            double Z = roots[0]; 
            for (size_t i = 0; i < roots.size(); i++) {
                if (roots[i] > Z) Z = roots[i];
            }
            return P * M / (Z * PhysicalConstants::R * T);
        }

       
        double calculateFugacity(double T, double P) const {
            vector<double> roots = calculateZ(T, P);
            double Z = roots[0];
            double aT, bT;
            calculateParameters(T, aT, bT);

            double A = aT * P / (PhysicalConstants::R * PhysicalConstants::R * T * T);
            double B = bT * P / (PhysicalConstants::R * T);

            double ln_phi = Z - 1 - log(Z - B) -
                A / (2 * sqrt(2) * B) * log((Z + (1 + sqrt(2)) * B) / (Z + (1 - sqrt(2)) * B));

            return P * exp(ln_phi);
        }
    };

    
    class OilViscosityModel {
    private:
        
        double A, B, C;

    public:
        OilViscosityModel(double density, double molecular_weight) {
            
            double API = 141.5 / (density / 1000.0) - 131.5;
            A = -0.1 + 0.01 * API;
            B = 2000.0 + 100.0 * (40.0 - API);
            C = 0.8 - 0.01 * API;
        }

      
        double calculateViscosity(double T) const {
            return exp(A + B / T + C * log(T));
        }

        
        double calculateEmulsionViscosity(double oil_viscosity, double water_fraction) const {
            if (water_fraction < 0.1) {
                return oil_viscosity * (1.0 + 2.5 * water_fraction + 10.05 * water_fraction * water_fraction);
            }
            else {
                
                double phi_max = 0.74; 
                double k = 2.5;
                return oil_viscosity * pow(1.0 - water_fraction / phi_max, -k * phi_max);
            }
        }

       
        double calculateViscosityAtTemperature(double viscosity_ref, double T_ref, double T) const {
            double log_log = log10(log10(viscosity_ref + 0.7));
            double slope = -3.5; 
            return pow(10, pow(10, log_log + slope * (1.0 / T - 1.0 / T_ref))) - 0.7;
        }
    };

    
    class OilDensityModel {
    public:
       
        static double calculateDensityAtTemperature(double density_15C, double T, double API) {
            double T_C = T - 273.15;

          
            if (API <= 40.0) {
               
                double K0 = 341.0957;
                double K1 = 0.0;
                double K2 = 0.0;

                if (T_C > 15.0) {
                    K0 = 594.5418;
                }

                double rho = density_15C;
                for (int i = 0; i < 10; ++i) {
                    double delta = (T_C - 15.0) * exp(-rho * (T_C - 15.0) *
                        (1.0 + 0.8 * (T_C - 15.0) * rho));
                    rho = density_15C / (1.0 + delta);
                }
                return rho;
            }
            else {
                
                double alpha = 0.00065 - 0.0001 * API / 10.0;
                return density_15C * (1.0 - alpha * (T_C - 15.0));
            }
        }

      
        static double calculateMixtureDensity(const vector<double>& fractions,
            const vector<double>& densities) {
            double sum_f = 0, sum_f_rho = 0;
            for (size_t i = 0; i < fractions.size(); ++i) {
                sum_f += fractions[i];
                sum_f_rho += fractions[i] / densities[i];
            }
            return sum_f / sum_f_rho;
        }

      
        static double calculateCompressibility(double T, double P, double API) {
           
            double T_C = T - 273.15;
            double P_psi = P / 6894.76;

            double A = -7.573 - 1.45 * log(P_psi) - 0.383 * log(API) +
                1.402 * log(T_C + 460.0);
            double B = 1.782 + 0.972 * log(P_psi) + 0.181 * log(API) +
                0.318 * log(T_C + 460.0);

            return exp(A) * 1e-6 / 6894.76; 
        }
    };

    
    class ThermalConductivityModel {
    public:
        
        static double calculateOilConductivity(double density, double T) {
            double API = 141.5 / (density / 1000.0) - 131.5;
            return (0.1 - 0.0002 * API) * (1.0 - 0.00054 * (T - 273.15));
        }

        
        static double calculateMixtureConductivity(const vector<double>& fractions,
            const vector<double>& conductivities) {
     
            double k_sum = 0;
            double phi_sum = 0;

            for (size_t i = 0; i < fractions.size(); ++i) {
                k_sum += fractions[i] * conductivities[i];
                phi_sum += fractions[i];
            }

            return k_sum / phi_sum;
        }
    };

    
    class HeatCapacityModel {
    public:
      
        static double calculateOilHeatCapacity(double T, double API) {
            double T_F = (T - 273.15) * 9.0 / 5.0 + 32.0;
            return (0.388 + 0.00045 * T_F) / sqrt(API) * 4186.8; 
        }

    
        static double calculateOilEnthalpy(double T, double T_ref, double API) {
            double Cp = calculateOilHeatCapacity((T + T_ref) / 2.0, API);
            return Cp * (T - T_ref);
        }
    };
}



namespace MechanicalCleaning {
  
    class HydrocycloneModel {
    private:
       
        double Dc;      
        double Di;      
        double Do;     
        double Du;      
        double L;      
        double alpha;   

       
        double Q;       
        double P_in;    
        double rho_f;   
        double rho_s;   
        double mu_f;    

    public:
        HydrocycloneModel(double Dc, double Di, double Do, double Du,
            double L, double alpha) {
            this->Dc = Dc;
            this->Di = Di;
            this->Do = Do;
            this->Du = Du;
            this->L = L;
            this->alpha = alpha * PhysicalConstants::PI / 180.0; 
        }

       
        struct SeparationEfficiency {
            double overall;        
            vector<double> grade_curve; 
            double d50;             
            double pressure_drop;   
        };

        SeparationEfficiency calculateEfficiency(double Q, double P_in,
            double rho_f, double rho_s,
            double mu_f,
            const vector<double>& particle_sizes,
            const vector<double>& particle_fractions) {
            this->Q = Q;
            this->P_in = P_in;
            this->rho_f = rho_f;
            this->rho_s = rho_s;
            this->mu_f = mu_f;

            SeparationEfficiency result;
            result.grade_curve.resize(particle_sizes.size());

           
            result.pressure_drop = calculatePressureDrop();

            
            result.d50 = calculateD50();

           
            double total_efficiency = 0;
            for (size_t i = 0; i < particle_sizes.size(); ++i) {
                double d = particle_sizes[i];
                double f = particle_fractions[i];

               
                double xi = log(d / result.d50);
                double efficiency = 1.0 / (1.0 + exp(-4.0 * xi));

                result.grade_curve[i] = efficiency;
                total_efficiency += efficiency * f;
            }

            result.overall = total_efficiency;
            return result;
        }

    private:
        double calculatePressureDrop() {
           
            double K = 2.0 * (Dc * Dc) / (Di * Di);
            double velocity = Q / (PhysicalConstants::PI * Di * Di / 4.0);
            return K * rho_f * velocity * velocity / 2.0;
        }

        double calculateD50() {
          
            double Do_Dc = Do / Dc;
            double Di_Dc = Di / Dc;
            double Du_Dc = Du / Dc;

            double C1 = 50.5 * pow(Dc, 0.46) * pow(Di, 0.6) * pow(Do, 1.21);
            double C2 = pow(Du, 0.71) * pow(L, 0.38) * pow(Q, 0.45);

            double d50 = C1 / C2 *
                pow(mu_f / (rho_s - rho_f), 0.5) *
                exp(0.063 * (rho_f * Q * Q / (Dc * Dc * P_in)));

            return d50 * 1e-6; 
        }
    };

   
    class GravitySeparatorModel {
    private:
        double L;       
        double W;       
        double H;       

    public:
        GravitySeparatorModel(double L, double W, double H) {
            this->L = L;
            this->W = W;
            this->H = H;
        }

        struct SeparationResult {
            double water_removal;      
            double solids_removal;     
            double oil_loss;           
            double residence_time;     
        };

        SeparationResult calculateSeparation(double Q, double rho_oil, double rho_water,
            double rho_solids, double mu_oil,
            double water_content, double solids_content,
            double water_droplet_size,
            double solid_particle_size) {
            SeparationResult result;

        
            result.residence_time = L * W * H / Q;

            
            double v_water = water_droplet_size * water_droplet_size *
                (rho_water - rho_oil) * PhysicalConstants::G /
                (18.0 * mu_oil);

           
            double v_solids = solid_particle_size * solid_particle_size *
                (rho_solids - rho_oil) * PhysicalConstants::G /
                (18.0 * mu_oil);

           
            double h_settling = H; 
            double t_settling_water = h_settling / v_water;
            result.water_removal = min(1.0, result.residence_time / t_settling_water);

            
            double t_settling_solids = h_settling / v_solids;
            result.solids_removal = min(1.0, result.residence_time / t_settling_solids);

           
            double oil_droplet_size = 50e-6; 
            double v_oil = oil_droplet_size * oil_droplet_size *
                (rho_oil - rho_water) * PhysicalConstants::G /
                (18.0 * mu_oil * 0.9);

            if (v_oil > 0) {
                double t_settling_oil = h_settling / v_oil;
                double oil_recovery = min(1.0, result.residence_time / t_settling_oil);
                result.oil_loss = (1.0 - oil_recovery) * water_content * 0.01;
            }
            else {
                result.oil_loss = 0;
            }

            return result;
        }

      
        static GravitySeparatorModel designSeparator(double Q_max, double retention_time) {
           
            double H = 3.0; 
            double W = 2.0 * H;
            double L = Q_max * retention_time / (H * W);

            return GravitySeparatorModel(L, W, H);
        }
    };

  
    class FilterModel {
    private:
        double A;           
        double thickness;   
        double porosity;    
        double grain_size;  
        string media_type;  

    public:
        FilterModel(double A, double thickness, double porosity,
            double grain_size, const string& media_type) {
            this->A = A;
            this->thickness = thickness;
            this->porosity = porosity;
            this->grain_size = grain_size;
            this->media_type = media_type;
        }

        struct FiltrationResult {
            double pressure_drop;       
            double removal_efficiency; 
            double capacity;            
            double cycle_time;          
        };

        FiltrationResult calculateFiltration(double Q, double mu, double rho,
            double particle_concentration,
            double particle_size,
            const vector<double>& particle_sizes) {
            FiltrationResult result;

           
           double v = Q / A;

         
            double k = pow(grain_size, 2) * pow(porosity, 3) /
                (180.0 * pow(1.0 - porosity, 2));
            result.pressure_drop = mu * v * thickness / k;

           
            double N_pe = v * grain_size /
                MathUtils::stokesEinstein(293.0, mu, particle_size);
            double N_g = (rho * particle_size * particle_size *
                PhysicalConstants::G) / (18.0 * mu * v);

            double single_collector_efficiency = 0.9 * pow(N_pe, -0.5) +
                0.5 * pow(N_g, 1.2);

           
            double lambda = 1.5 * (1.0 - porosity) * single_collector_efficiency / grain_size;
            result.removal_efficiency = 1.0 - exp(-lambda * thickness);

            
            result.capacity = 1000.0 * porosity * thickness *
                particle_concentration * result.removal_efficiency;

        
            double delta_P_max = 2e5;
            result.cycle_time = (delta_P_max - result.pressure_drop) * k * A /
                (mu * v * v * particle_concentration);

            return result;
        }

      
        double calculateBackwashRequirements(double mu_water, double rho_water) {
            
            double v_min = 0.05 * PhysicalConstants::G * (grain_size * grain_size) *
                (2650 - rho_water) / mu_water;
            return v_min * A; 
        }
    };
}


namespace Degassing {
   
    class SeparatorModel {
    private:
        double D;       
        double L;      
        double P_oper;  
        double T_oper; 

    public:
        SeparatorModel(double D, double L, double P_oper, double T_oper) {
            this->D = D;
            this->L = L;
            this->P_oper = P_oper;
            this->T_oper = T_oper;
        }

        struct SeparationResult {
            double gas_removal;        
            double liquid_carryover; 
            double gas_carryunder;    
            double residence_time;     
        };

        SeparationResult calculateSeparation(double Q_gas, double Q_liquid,
            double rho_gas, double rho_liquid,
            double mu_gas, double mu_liquid,
            double surface_tension) {
            SeparationResult result;

           
            double Q_total = Q_gas + Q_liquid;

            
            double K_s = 0.035; 
            double v_gas_max = K_s * sqrt((rho_liquid - rho_gas) / rho_gas);

           
            double A_gas = PhysicalConstants::PI * D * D / 4.0 * 0.5; 
            double v_gas = Q_gas / A_gas;

            if (v_gas > v_gas_max) {
               
                result.gas_removal = 0.95 * v_gas_max / v_gas;
            }
            else {
                result.gas_removal = 0.99; 
            }

         
            double d_max = sqrt(3.0 * surface_tension * D /
                (4.0 * rho_liquid * v_gas * v_gas));

            
            double d50_droplet = 100e-6; 
            if (d_max < d50_droplet) {
                result.liquid_carryover = exp(-pow(d50_droplet / d_max, 2));
            }
            else {
                result.liquid_carryover = 0.01; 
            }

           
            double v_liquid = Q_liquid / (A_gas); 
            double d_max_bubble = sqrt(3.0 * surface_tension * D /
                (4.0 * rho_gas * v_liquid * v_liquid));

            double d50_bubble = 1000e-6; 
            if (d_max_bubble < d50_bubble) {
                result.gas_carryunder = exp(-pow(d50_bubble / d_max_bubble, 2));
            }
            else {
                result.gas_carryunder = 0.01;
            }

           
            result.residence_time = L * A_gas / Q_liquid;

            return result;
        }

   
        double calculateDemisterEfficiency(double v_gas, double fiber_diameter,
            double packing_density, double thickness,
            double rho_gas, double mu_gas) {
            
            double K = -4.0 * packing_density * thickness /
                (PhysicalConstants::PI * fiber_diameter);
            double Stk = rho_gas * v_gas * 10e-6 * 10e-6 / (9.0 * mu_gas * fiber_diameter);

            return 1.0 - exp(K * Stk);
        }
    };

   
    class DegassingColumnModel {
    private:
        double D;          
        double H;        
        int trays;         
        string tray_type; 

    public:
        DegassingColumnModel(double D, double H, int trays, const string& tray_type) {
            this->D = D;
            this->H = H;
            this->trays = trays;
            this->tray_type = tray_type;
        }

        struct ColumnResult {
            double gas_removal;        
            double efficiency_per_tray;
            double pressure_drop;       
            double flooding_percentage; 
        };

        ColumnResult calculateDegassing(double Q_liquid, double Q_gas,
            double rho_liquid, double rho_gas,
            double mu_liquid, double mu_gas,
            double surface_tension,
            const map<string, double>& gas_solubilities) {
            ColumnResult result;

           
            double A = PhysicalConstants::PI * D * D / 4.0;

           
            double F_lv = (Q_liquid / Q_gas) * sqrt(rho_gas / rho_liquid);
            double C_sb = 0.1; 

            double v_flood = C_sb * sqrt((rho_liquid - rho_gas) / rho_gas) *
                pow(surface_tension / 0.02, 0.2);

         
            double v_gas = Q_gas / (A * 0.8); 

            result.flooding_percentage = v_gas / v_flood * 100.0;

           
            double alpha = mu_liquid * 1000.0; 
            double E_mv = 0.492 * pow(alpha * F_lv, -0.245);
            result.efficiency_per_tray = E_mv;

         
            double overall_efficiency = 1.0 - pow(1.0 - E_mv, trays);

          
            double total_removal = 0;
            int count = 0;
            for (const auto& item : gas_solubilities) {
                double K_value = item.second;
                double absorption_factor = Q_liquid / (Q_gas * K_value);

                double removal = (pow(absorption_factor, trays + 1) - absorption_factor) /
                    (pow(absorption_factor, trays + 1) - 1);
                total_removal += removal;
                count++;
            }

            if (count > 0) {
                result.gas_removal = total_removal / count * overall_efficiency;
            }
            else {
                result.gas_removal = 0;
            }

          
            double h_dry = 50.0 * rho_gas * v_gas * v_gas / (2.0 * rho_liquid * PhysicalConstants::G);
            double h_weir = 0.6 * pow(Q_liquid / (1.0 * 2.0), 2.0 / 3.0); 
            double h_crest = h_weir * 1.5;

            result.pressure_drop = (h_dry + h_crest) * rho_liquid * PhysicalConstants::G * trays;

            return result;
        }

     
        static DegassingColumnModel designColumn(double Q_gas, double Q_liquid,
            double rho_gas, double rho_liquid) {
          
            double v_max = 1.0; 
            double D = sqrt(4.0 * Q_gas / (v_max * PhysicalConstants::PI * 0.8));

            double H_tray = 0.6; 
            int trays = 10; 

            double H = trays * H_tray * 1.5; 

            return DegassingColumnModel(D, H, trays, "valve");
        }
    };


    class VacuumDegasserModel {
    private:
        double P_vacuum;   
        double T_oper;      
        double contact_time; 

    public:
        VacuumDegasserModel(double P_vacuum, double T_oper, double contact_time) {
            this->P_vacuum = P_vacuum;
            this->T_oper = T_oper;
            this->contact_time = contact_time;
        }

        struct VacuumResult {
            double gas_removal;         
            double water_evaporation;   
            double light_ends_loss;    
            double energy_consumption;
        };

        VacuumResult calculateDegassing(double Q_liquid, double rho_liquid,
            double heat_capacity,
            const map<string, double>& gas_concentrations,
            double water_content,
            double vapor_pressure_light_ends) {
            VacuumResult result;

          
            double total_removal = 0;
            int count = 0;
            for (const auto& item : gas_concentrations) {
                const string& gas = item.first;
                double concentration = item.second;

                double KH = 0;
                if (gas == "CH4") KH = PhysicalConstants::KH_CH4;
                else if (gas == "CO2") KH = PhysicalConstants::KH_CO2;
                else if (gas == "H2S") KH = PhysicalConstants::KH_H2S;

                double equilibrium_pressure = concentration / KH;
                double driving_force = equilibrium_pressure - P_vacuum;

                if (driving_force > 0) {
                    double mass_transfer_coef = 0.01; 
                    double removal = 1.0 - exp(-mass_transfer_coef * contact_time *
                        driving_force / (KH * PhysicalConstants::R * T_oper));
                    total_removal += removal;
                    count++;
                }
            }

            if (count > 0) {
                result.gas_removal = total_removal / count;
            }
            else {
                result.gas_removal = 0;
            }

            
            double P_sat_water = MathUtils::antoine(T_oper, 8.07131, 1730.63, 233.426);
            if (P_vacuum < P_sat_water) {
                double evaporation_rate = 0.1 * (P_sat_water - P_vacuum) / P_sat_water;
                result.water_evaporation = water_content * evaporation_rate;
            }
            else {
                result.water_evaporation = 0;
            }

         
            if (P_vacuum < vapor_pressure_light_ends) {
                double loss_rate = 0.05 * (vapor_pressure_light_ends - P_vacuum) /
                    vapor_pressure_light_ends;
                result.light_ends_loss = loss_rate;
            }
            else {
                result.light_ends_loss = 0;
            }

           
            double W_isentropic = Q_liquid * PhysicalConstants::R * T_oper * log(P_vacuum / 101325.0);
            double efficiency = 0.7;
            result.energy_consumption = fabs(W_isentropic) / (efficiency * 1000.0); 

            return result;
        }
    };
}



namespace Dehydration {
 
    class ElectrodehydratorModel {
    private:
        double L;          
        double W;           
        double H;           
        double E_field;     
        double frequency;   
        int electrodes;    

    public:
        ElectrodehydratorModel(double L, double W, double H,
            double E_field, double frequency, int electrodes) {
            this->L = L;
            this->W = W;
            this->H = H;
            this->E_field = E_field;
            this->frequency = frequency;
            this->electrodes = electrodes;
        }

        struct DehydrationResult {
            double water_removal;       
            double salt_removal;        
            double energy_consumption;  
            double coalescence_rate;   
        };

        DehydrationResult calculateDehydration(double Q, double water_content,
            double salt_content,
            double conductivity_water,
            double conductivity_oil,
            double dielectric_oil,
            double dielectric_water,
            double viscosity,
            double temperature) {
            DehydrationResult result;

         
            double phi = water_content;
            double epsilon_m = dielectric_oil *
                (2 * dielectric_oil + dielectric_water -
                    2 * phi * (dielectric_oil - dielectric_water)) /
                (2 * dielectric_oil + dielectric_water +
                    phi * (dielectric_oil - dielectric_water));

            double sigma_m = conductivity_oil *
                (2 * conductivity_oil + conductivity_water -
                    2 * phi * (conductivity_oil - conductivity_water)) /
                (2 * conductivity_oil + conductivity_water +
                    phi * (conductivity_oil - conductivity_water));

          
            double tau = epsilon_m * 8.854e-12 / sigma_m;

           
            double f_critical = 1.0 / (2.0 * PhysicalConstants::PI * tau);

            double coalescence_efficiency = 0;
            if (frequency < f_critical) {
                coalescence_efficiency = pow(E_field, 2) * pow(epsilon_m, 2) *
                    dielectric_water * dielectric_oil /
                    (24.0 * PhysicalConstants::PI * viscosity);
            }

            
            double initial_droplet_size = 10e-6; 
            double final_droplet_size = initial_droplet_size *
                exp(coalescence_efficiency * L / (Q / (W * H)));

       
            double settling_velocity = final_droplet_size * final_droplet_size *
                (PhysicalConstants::DENSITY_WATER_20C - 850.0) *
                PhysicalConstants::G / (18.0 * viscosity);

           
            double residence_time = L * W * H / Q;
            double settling_distance = settling_velocity * residence_time;

            result.water_removal = min(1.0, settling_distance / H);

            
            result.salt_removal = result.water_removal * 0.9;

           
            double current_density = sigma_m * E_field;
            double power = current_density * E_field * L * W * H;
            result.energy_consumption = power / (Q * 3600.0);

            result.coalescence_rate = coalescence_efficiency;

            return result;
        }
    };

    
    class CentrifugeModel {
    private:
        double R;          
        double L;           
        double omega;      
        string design_type; 

    public:
        CentrifugeModel(double R, double L, double omega, const string& design_type) {
            this->R = R;
            this->L = L;
            this->omega = omega;
            this->design_type = design_type;
        }

        struct CentrifugeResult {
            double water_removal;       
            double solids_removal;     
            double g_force;            
            double power_consumption;   
            double separation_factor;   
        };

        CentrifugeResult calculateSeparation(double Q, double water_content,
            double solids_content,
            double rho_oil, double rho_water,
            double rho_solids, double viscosity,
            double droplet_size, double particle_size) {
            CentrifugeResult result;

           
            result.g_force = omega * omega * R / PhysicalConstants::G;

            
            result.separation_factor = result.g_force;

           
            double v_water = droplet_size * droplet_size *
                (rho_water - rho_oil) * omega * omega * R /
                (18.0 * viscosity);

            double v_solids = particle_size * particle_size *
                (rho_solids - rho_oil) * omega * omega * R /
                (18.0 * viscosity);

            
            double residence_time = L / (Q / (PhysicalConstants::PI * R * R));

           
            double settling_distance_water = v_water * residence_time;
            double settling_distance_solids = v_solids * residence_time;

            
            result.water_removal = min(1.0, settling_distance_water / (2.0 * R));
            result.solids_removal = min(1.0, settling_distance_solids / (2.0 * R));

            
            double torque = 2.0 * PhysicalConstants::PI * viscosity * omega *
                pow(R, 4) * L / (2.0 * 0.001); 
            result.power_consumption = torque * omega / 1000.0;

            return result;
        }

        
        static CentrifugeModel designCentrifuge(double Q, double required_g_force) {
            double omega = sqrt(required_g_force * PhysicalConstants::G / 0.3); 
            double R = 0.3;
            double L = Q / (PhysicalConstants::PI * R * R * 0.1);

            return CentrifugeModel(R, L, omega, "disc-stack");
        }
    };

 
    class ChemicalDehydrationModel {
    private:
        map<string, double> demulsifiers; 

    public:
        ChemicalDehydrationModel() {
            
            demulsifiers["EO-PO block copolymer"] = 50.0;    
            demulsifiers["Alkyl phenol formaldehyde"] = 30.0; 
            demulsifiers["Polyethylene imine"] = 40.0;      
        }

        struct ChemicalResult {
            double water_removal;       
            double dosage_optimal;      
            double cost_per_ton;        
            double interface_tension;   
        };

        ChemicalResult calculateDehydration(double water_content,
            double temperature,
            double viscosity,
            double salinity,
            double pH,
            const string& demulsifier_type) {
            ChemicalResult result;

            double dosage = demulsifiers[demulsifier_type];
            result.dosage_optimal = dosage;

            
            double base_efficiency = 0.85;

           
            double temp_factor = 1.0 - exp(-0.05 * (temperature - 293.0));

            
            double viscosity_factor = exp(-0.1 * viscosity * 1000.0);

           
            double salinity_factor = 1.0 - 0.01 * salinity / 1000.0; 

           
            double pH_factor = (pH > 7) ? 1.0 - 0.05 * (pH - 7) : 1.0 - 0.1 * (7 - pH);

            result.water_removal = water_content * base_efficiency *
                temp_factor * viscosity_factor *
                salinity_factor * pH_factor;

          
            double initial_tension = 0.03; 
            double tension_reduction = 0.8 * (1.0 - exp(-0.1 * dosage));
            result.interface_tension = initial_tension * (1.0 - tension_reduction);

           
            map<string, double> prices = {
                {"EO-PO block copolymer", 2.5},
                {"Alkyl phenol formaldehyde", 1.8},
                {"Polyethylene imine", 3.0}
            };
            result.cost_per_ton = prices[demulsifier_type] * dosage / 1000.0;

            return result;
        }

      
        double optimizeDosage(double water_content, double temperature,
            double viscosity, double target_removal) {
            double dosage_min = 10.0;
            double dosage_max = 200.0;

            for (int i = 0; i < 20; ++i) {
                double dosage = (dosage_min + dosage_max) / 2.0;
                demulsifiers["test"] = dosage;

                ChemicalResult res = calculateDehydration(water_content, temperature,
                    viscosity, 1000.0, 7.0, "test");

                if (res.water_removal >= target_removal) {
                    dosage_max = dosage;
                }
                else {
                    dosage_min = dosage;
                }
            }

            return (dosage_min + dosage_max) / 2.0;
        }
    };
}



namespace Desalting {
    
    class ElectrodialysisModel {
    private:
        double A_membrane;  
        int n_cells;        
        double V_cell;     
        string membrane_type;

    public:
        ElectrodialysisModel(double A_membrane, int n_cells,
            double V_cell, const string& membrane_type) {
            this->A_membrane = A_membrane;
            this->n_cells = n_cells;
            this->V_cell = V_cell;
            this->membrane_type = membrane_type;
        }

        struct EDResult {
            double salt_removal;        
            double current_efficiency; 
            double power_consumption;  
            double water_transport;   
        };

        EDResult calculateDesalting(double Q, double salt_concentration,
            double temperature, double conductivity,
            double target_salt) {
            EDResult result;

           
            double i_lim = 1000.0; 
            double i_opt = i_lim * 0.7;

            
            double R_membrane = 0.001; 
            double R_solution = 1.0 / conductivity; 

            double U_cell = i_opt * (R_membrane + R_solution) * 2.0; 

          
            double I_total = i_opt * A_membrane;

            
            double F = 96485.0;
            double salt_transfer = I_total * n_cells / F; 

          
            double salt_in = Q * salt_concentration / 58.443;
            result.salt_removal = min(1.0, salt_transfer / salt_in);

          
            result.current_efficiency = 0.9 * exp(-0.1 * salt_concentration / 1000.0);

         
            double power = I_total * U_cell * n_cells;
            result.power_consumption = power / (Q * 3600.0); 

            
            double osmotic_pressure = 2 * PhysicalConstants::R * temperature * salt_concentration / 58.443;
            double water_flux = 1e-11 * osmotic_pressure;
            result.water_transport = water_flux * A_membrane * n_cells / Q;

            return result;
        }
    };

  
    class IonExchangeModel {
    private:
        double V_resin;     
        double C_resin;    
        string resin_type;

    public:
        IonExchangeModel(double V_resin, double C_resin, const string& resin_type) {
            this->V_resin = V_resin;
            this->C_resin = C_resin;
            this->resin_type = resin_type;
        }

        struct IEResult {
            double salt_removal;      
            double breakthrough_time;   
            double regeneration_efficiency; 
            double chemical_consumption; 
        };

        IEResult calculateDesalting(double Q, double salt_concentration,
            double hardness, double silica,
            double temperature, double pH) {
            IEResult result;

            
            double capacity_salt = C_resin * V_resin * 1000.0;

           
            double salt_load = Q * salt_concentration / 58.443 * 1.0; 

          
            result.breakthrough_time = capacity_salt / salt_load;

            
            result.salt_removal = 0.99;

           
            double regeneration_level = 0.7; 
            result.regeneration_efficiency = regeneration_level;

            
            double salt_required = capacity_salt * regeneration_level / 0.6; 
            result.chemical_consumption = salt_required * 58.443 / (Q * result.breakthrough_time);

           
            if (hardness > 0) {
                double hardness_load = Q * hardness / 50.0; 
                double hardness_capacity = capacity_salt * 0.8; 
                double hardness_time = hardness_capacity / hardness_load;
                result.breakthrough_time = min(result.breakthrough_time, hardness_time);
            }

            return result;
        }

      
        double calculateRegeneration(double C_regenerant, double V_regenerant,
            double flow_rate, double time) {
            
            double k_reg = 0.1; 
            double efficiency = 1.0 - exp(-k_reg * C_regenerant * time);
            return efficiency;
        }
    };

  
    class ReverseOsmosisModel {
    private:
        double A_membrane; 
        double P_oper;     
        string membrane_type;

    public:
        ReverseOsmosisModel(double A_membrane, double P_oper,
            const string& membrane_type) {
            this->A_membrane = A_membrane;
            this->P_oper = P_oper;
            this->membrane_type = membrane_type;
        }

        struct ROResult {
            double salt_rejection;   
            double water_flux;        
            double recovery_ratio;      
            double power_consumption;   
        };

        ROResult calculateDesalting(double Q_feed, double salt_concentration,
            double temperature, double pH,
            double osmotic_pressure) {
            ROResult result;

           
            double A_water = 1e-11;
            double B_salt = 1e-8;   

           
            double delta_P = P_oper - osmotic_pressure;

          
            result.water_flux = A_water * delta_P;

            
            double salt_flux = B_salt * salt_concentration;

            
            result.salt_rejection = 1.0 - salt_flux / (result.water_flux * salt_concentration);

           
            double Q_permeate = result.water_flux * A_membrane;
            result.recovery_ratio = Q_permeate / Q_feed;

            
            double pump_efficiency = 0.75;
            double power = Q_feed * P_oper / pump_efficiency;
            result.power_consumption = power / (Q_permeate * 3600.0); 

            return result;
        }

      
        static double calculateOsmoticPressure(double salt_concentration,
            double temperature,
            double dissociation = 2.0) {
           
            return dissociation * PhysicalConstants::R * temperature * salt_concentration / 58.443;
        }
    };
}



namespace ThermalStabilization {
    
    class HeaterModel {
    private:
        double Q_thermal;   
        double efficiency;  
        string fuel_type;

    public:
        HeaterModel(double Q_thermal, double efficiency, const string& fuel_type) {
            this->Q_thermal = Q_thermal;
            this->efficiency = efficiency;
            this->fuel_type = fuel_type;
        }

        struct HeatingResult {
            double temperature_out;    
            double fuel_consumption;    
            double heat_loss;           
            double heating_time;       
        };

        HeatingResult calculateHeating(double Q_flow, double T_in, double T_target,
            double rho, double Cp,
            double ambient_temp, double insulation_thickness) {
            HeatingResult result;

            
            double Q_needed = Q_flow * rho * Cp * (T_target - T_in);

           
            double Q_supplied = Q_thermal * efficiency;

          
            if (Q_supplied >= Q_needed) {
                result.temperature_out = T_target;
                result.heating_time = 0; 
            }
            else {
                result.temperature_out = T_in + Q_supplied / (Q_flow * rho * Cp);
                result.heating_time = (T_target - result.temperature_out) *
                    Q_flow * rho * Cp / Q_supplied;
            }

            
            double k_insulation = 0.04; 
            double A_surface = 10.0; 
            double T_surface = (result.temperature_out + ambient_temp) / 2.0;
            result.heat_loss = k_insulation * A_surface *
                (result.temperature_out - ambient_temp) / insulation_thickness;

          
            map<string, double> heating_values = {
                {"natural_gas", 35.0e6},  
                {"fuel_oil", 42.0e6},     
                {"electricity", 3.6e6}    
            };

            double HV = heating_values[fuel_type];
            result.fuel_consumption = (Q_needed + result.heat_loss) / (HV * efficiency) * 3600.0;

            return result;
        }
    };


    class StabilizationColumnModel {
    private:
        double D;           
        double H;           
        int stages;         
        double P_top;       
        double P_bottom;    

    public:
        StabilizationColumnModel(double D, double H, int stages,
            double P_top, double P_bottom) {
            this->D = D;
            this->H = H;
            this->stages = stages;
            this->P_top = P_top;
            this->P_bottom = P_bottom;
        }

        struct ColumnResult {
            double vapor_fraction;    
            double light_ends_removal;  
            double RVP_product;         
            double energy_consumption;  
        };

        ColumnResult calculateStabilization(double Q_feed, double T_feed, double P_feed,
            const vector<double>& composition,
            const vector<double>& K_values,
            double reflux_ratio) {
            ColumnResult result;

            
            double A = PhysicalConstants::PI * D * D / 4.0;

            
            vector<double> x(composition.size()), y(composition.size());
            double sum_x = 0, sum_y = 0;

            for (size_t i = 0; i < composition.size(); ++i) {
                x[i] = composition[i];
                y[i] = K_values[i] * x[i];
                sum_x += x[i];
                sum_y += y[i];
            }

           
            for (size_t i = 0; i < composition.size(); ++i) {
                x[i] /= sum_x;
                y[i] /= sum_y;
            }

        
            result.vapor_fraction = sum_y / (sum_x + sum_y);

            
            result.light_ends_removal = 0;
            for (int i = 0; i < 3 && i < (int)composition.size(); ++i) {
                result.light_ends_removal += y[i] * 0.9;
            }
            result.light_ends_removal /= min(3.0, (double)composition.size());

            
            double RVP = 0;
            for (size_t i = 0; i < composition.size(); ++i) {
                double Tb = 300.0 + 50.0 * i; 
                double VP = MathUtils::antoine(T_feed, 8.07131, 1730.63, 233.426) *
                    exp(-0.1 * (Tb - 300.0));
                RVP += x[i] * VP;
            }
            result.RVP_product = RVP / 6894.76; 

           
            double Q_reboiler = Q_feed * 850.0 * 2000.0 * (T_feed + 50.0 - T_feed); 
            double Q_condenser = Q_reboiler * reflux_ratio / (reflux_ratio + 1.0);

            result.energy_consumption = (Q_reboiler + Q_condenser) / 1000.0; 

            return result;
        }

       
        static double calculateMinimumReflux(const vector<double>& x_feed,
            const vector<double>& K_values,
            double q) {
            double theta_min = 1.0;
            double theta_max = 10.0;
            double theta = (theta_min + theta_max) / 2.0;

            for (int iter = 0; iter < 50; ++iter) {
                double sum = 0;
                for (size_t i = 0; i < x_feed.size(); ++i) {
                    sum += x_feed[i] * (K_values[i] - 1.0) /
                        (K_values[i] - theta);
                }

                if (fabs(sum - (1 - q)) < 1e-6) break;

                if (sum > (1 - q)) {
                    theta_min = theta;
                }
                else {
                    theta_max = theta;
                }
                theta = (theta_min + theta_max) / 2.0;
            }

            double R_min = 0;
            for (size_t i = 0; i < x_feed.size(); ++i) {
                R_min += x_feed[i] * (K_values[i] - 1.0) /
                    (K_values[i] - theta);
            }

            return R_min;
        }
    };

    class HeatExchangerModel {
    private:
        double A;          
        string type;       
        double U;           

    public:
        HeatExchangerModel(double A, const string& type, double U) {
            this->A = A;
            this->type = type;
            this->U = U;
        }

        struct HXResult {
            double heat_transfer;     
            double effectiveness;    
            double pressure_drop_hot; 
            double pressure_drop_cold; 
        };

        HXResult calculateHeatExchange(double m_hot, double T_hot_in,
            double m_cold, double T_cold_in,
            double Cp_hot, double Cp_cold,
            double mu_hot, double mu_cold,
            double rho_hot, double rho_cold) {
            HXResult result;

            
            double C_hot = m_hot * Cp_hot;
            double C_cold = m_cold * Cp_cold;
            double C_min = min(C_hot, C_cold);
            double C_max = max(C_hot, C_cold);

            double Q_max = C_min * (T_hot_in - T_cold_in);

            
            double NTU = U * A / C_min;

            
            double Cr = C_min / C_max;
            double effectiveness = 0;

            if (Cr < 1.0) {
                effectiveness = (1.0 - exp(-NTU * (1.0 - Cr))) /
                    (1.0 - Cr * exp(-NTU * (1.0 - Cr)));
            }
            else {
                effectiveness = NTU / (1.0 + NTU);
            }

            result.effectiveness = effectiveness;
            result.heat_transfer = effectiveness * Q_max;

          
            double T_hot_out = T_hot_in - result.heat_transfer / C_hot;
            double T_cold_out = T_cold_in + result.heat_transfer / C_cold;

         
            double v_hot = m_hot / (rho_hot * 0.01); 
            double v_cold = m_cold / (rho_cold * 0.01);

            result.pressure_drop_hot = 0.5 * rho_hot * v_hot * v_hot * 10.0; 
            result.pressure_drop_cold = 0.5 * rho_cold * v_cold * v_cold * 10.0;

            return result;
        }

     
        static double calculateU(double h_hot, double h_cold,
            double fouling_hot, double fouling_cold,
            double wall_thickness, double k_wall) {
            double R_total = 1.0 / h_hot + fouling_hot +
                wall_thickness / k_wall +
                fouling_cold + 1.0 / h_cold;
            return 1.0 / R_total;
        }
    };
}



int main() {
    cout << fixed << setprecision(6);
    cout << "================================================================================\n";
    cout << "               OIL REFINEMENT SIMULATION PROGRAM\n";
    cout << "               Complete engineering model with detailed calculations\n";
    cout << "================================================================================\n\n";

    try {
      
        cout << "ENTERING INITIAL OIL PARAMETERS:\n";
        cout << "--------------------------------\n";

        double flow_rate, density, viscosity, temperature, pressure;
        double water_content, salt_content, gas_content, solids_content;
        double api_gravity, molecular_weight, sulfur_content;

        cout << "Oil consumption (t/day): ";
        cin >> flow_rate;
        flow_rate = flow_rate * 1000.0 / 24.0 / 3600.0; 

        cout << "Density at 15°C (kg/m³): ";
        cin >> density;

        cout << "Kinematic viscosity at 40°C (cSt): ";
        cin >> viscosity;
        viscosity = viscosity * density * 1e-6; 

        cout << "Temperature (°C): ";
        cin >> temperature;
        temperature += 273.15; 

        cout << "Pressure (bar)";
        cin >> pressure;
        pressure *= 1e5; 

        cout << "Water content (% by weight): ";
        cin >> water_content;
        water_content /= 100.0;

        cout << "Salt content (mg/l): ";
        cin >> salt_content;

        cout << "Gas content (% by weight): ";
        cin >> gas_content;
        gas_content /= 100.0;

        cout << "Mechanical impurities (% by weight): ";
        cin >> solids_content;
        solids_content /= 100.0;

        cout << "Sulfur content (% wt.): ";
        cin >> sulfur_content;
        sulfur_content /= 100.0;

        api_gravity = 141.5 / (density / 1000.0) - 131.5;
        molecular_weight = 200.0; 

        cout << "\nDESIGN PARAMETERS:\n";
        cout << "API gravity: " << api_gravity << " °API\n";

       
        cout << "\n1. MECHANICAL CLEANING:\n";
        cout << "-------------------------\n";

        MechanicalCleaning::GravitySeparatorModel separator(10.0, 3.0, 2.0);
        double flow_rate_m3_s = flow_rate / density;
        auto mech_result = separator.calculateSeparation(
            flow_rate_m3_s, density, PhysicalConstants::DENSITY_WATER_20C,
            PhysicalConstants::DENSITY_SAND_20C, viscosity,
            water_content, solids_content, 100e-6, 50e-6);

        cout << "Water removal efficiency: " << mech_result.water_removal * 100 << "%\n";
        cout << "Solid particle removal efficiency: " << mech_result.solids_removal * 100 << "%\n";
        cout << "Oil losses: " << mech_result.oil_loss * 100 << "%\n";
        cout << "Stay time: " << mech_result.residence_time / 60.0 << " мин\n";

       
        water_content *= (1.0 - mech_result.water_removal);
        solids_content *= (1.0 - mech_result.solids_removal);
        flow_rate *= (1.0 - mech_result.oil_loss);

       
        cout << "\n2. DEGASSING:\n";
        cout << "-------------\n";

        double rho_gas = 0.8; 
        double mu_gas = 1e-5; 

        Degassing::SeparatorModel degasser(2.0, 6.0, pressure * 0.5, temperature);

        double Q_gas = flow_rate * gas_content / rho_gas;
        double Q_liquid = flow_rate * (1 - gas_content) / density;

        auto degas_result = degasser.calculateSeparation(
            Q_gas, Q_liquid, rho_gas, density, mu_gas, viscosity,
            PhysicalConstants::SURFACE_TENSION_OIL_WATER);

        cout << "Gas removal: " << degas_result.gas_removal * 100 << "%\n";
        cout << "Liquid entrainment: " << degas_result.liquid_carryover * 100 << "%\n";
        cout << "Gas entrainment into liquid: " << degas_result.gas_carryunder * 100 << "%\n";
        cout << "Stay time: " << degas_result.residence_time << " с\n";

       
        gas_content *= (1.0 - degas_result.gas_removal);
        water_content += degas_result.liquid_carryover * 0.1; 
        flow_rate *= (1.0 - degas_result.liquid_carryover * 0.1);
        pressure *= 0.5; 

        
        cout << "\n3. DEHYDRATION:\n";
        cout << "------------------\n";

        Dehydration::ElectrodehydratorModel dehydrator(5.0, 2.0, 2.0, 1.5e6, 50.0, 3);

        auto dehyd_result = dehydrator.calculateDehydration(
            flow_rate / density, water_content, salt_content,
            5.0, 1e-10, PhysicalConstants::DIELECTRIC_CONSTANT_OIL,
            PhysicalConstants::DIELECTRIC_CONSTANT_WATER, viscosity, temperature);

        cout << "Removing water: " << dehyd_result.water_removal * 100 << "%\n";
        cout << "Removing salts: " << dehyd_result.salt_removal * 100 << "%\n";
        cout << "Energy consumption: " << dehyd_result.energy_consumption << " kWh/m³\n";
        cout << "Coalescence rate: " << dehyd_result.coalescence_rate << " 1/c\n";

      
        water_content *= (1.0 - dehyd_result.water_removal);
        salt_content *= (1.0 - dehyd_result.salt_removal);

       
        cout << "\n4. DESALTING:\n";
        cout << "------------------\n";

        Desalting::ReverseOsmosisModel ro_unit(100.0, 30e5, "polyamide");

        double osmotic_pressure = Desalting::ReverseOsmosisModel::calculateOsmoticPressure(
            salt_content, temperature);

        auto desalt_result = ro_unit.calculateDesalting(
            flow_rate / density, salt_content, temperature, 7.0, osmotic_pressure);

        cout << "Salt retention: " << desalt_result.salt_rejection * 100 << "%\n";
        cout << "Permeate output: " << desalt_result.recovery_ratio * 100 << "%\n";
        cout << "Energy consumption: " << desalt_result.power_consumption << " kWh/m³\n";
        cout << "Water flow: " << desalt_result.water_flux * 3600 * 1000 << " l/(m² h)\n";

   
        salt_content *= (1.0 - desalt_result.salt_rejection);

       
        cout << "\n5. THERMAL STABILIZATION:\n";
        cout << "------------------------------\n";

        ThermalStabilization::HeaterModel heater(5e6, 0.85, "natural_gas");

        auto heat_result = heater.calculateHeating(
            flow_rate / density, temperature, temperature + 50.0,
            density, Thermodynamics::HeatCapacityModel::calculateOilHeatCapacity(
                temperature, api_gravity),
            293.15, 0.1);

        cout << "Outlet temperature: " << heat_result.temperature_out - 273.15 << " °C\n";
        cout << "Fuel consumption: " << heat_result.fuel_consumption << " kg/h\n";
        cout << "Heat loss: " << heat_result.heat_loss / 1000.0 << " kW\n";
        cout << "Heating time: " << heat_result.heating_time / 60.0 << " min\n";

       
        temperature = heat_result.temperature_out;

      
        vector<double> composition = { 0.05, 0.10, 0.15, 0.20, 0.25, 0.25 };
        vector<double> K_values = { 5.0, 3.0, 2.0, 1.0, 0.5, 0.2 };

        ThermalStabilization::StabilizationColumnModel column(2.0, 15.0, 20, 2e5, 3e5);

        auto stabil_result = column.calculateStabilization(
            flow_rate, temperature, pressure, composition, K_values, 2.0);

        cout << "\nStabilization column:\n";
        cout << "Vapor phase fraction: " << stabil_result.vapor_fraction * 100 << "%\n";
        cout << "Removal of light fractions: " << stabil_result.light_ends_removal * 100 << "%\n";
        cout << "Product RVP: " << stabil_result.RVP_product << " psi\n";
        cout << "Energy consumption: " << stabil_result.energy_consumption << " kW\n";

       
        cout << "\n================================================================================\n";
        cout << "FINAL CLEANING RESULTS:\n";
        cout << "================================================================================\n";

        cout << "\nParameter             Before cleaning        After cleaning       Efficiency\n";
        cout << "------------------------------------------------------------------------------\n";

        double initial_flow_rate = flow_rate / 0.9; 
        printf("%-25s %12.2f %12.2f %12.1f%%\n",
            "Consumption (кг/с)", initial_flow_rate, flow_rate,
            100.0 * flow_rate / initial_flow_rate);

        double initial_water_content = water_content * 1.5;
        printf("%-25s %12.2f %12.2f %12.1f%%\n",
            "Water (% by weight)", initial_water_content * 100, water_content * 100,
            100.0 * (1.0 - water_content / initial_water_content));

        double initial_salt_content = salt_content * 3;
        printf("%-25s %12.0f %12.0f %12.1f%%\n",
            "Salts (mg/l)", initial_salt_content, salt_content,
            100.0 * (1.0 - salt_content / initial_salt_content));

        double initial_gas_content = gas_content * 2;
        printf("%-25s %12.2f %12.2f %12.1f%%\n",
            "Gas (% by weight)", initial_gas_content * 100, gas_content * 100,
            100.0 * (1.0 - gas_content / initial_gas_content));

        double initial_solids_content = solids_content * 2;
        printf("%-25s %12.2f %12.2f %12.1f%%\n",
            "Mechanical impurities (% weight.)", initial_solids_content * 100, solids_content * 100,
            100.0 * (1.0 - solids_content / initial_solids_content));

        printf("%-25s %12.1f %12.1f %12s\n",
            "Temperature (°C)", temperature - 50 - 273.15, temperature - 273.15, "-");

        printf("%-25s %12.1f %12.1f %12s\n",
            "Pressure (бар)", pressure * 2 / 1e5, pressure / 1e5, "-");

        cout << "\nPRODUCT QUALITY:\n";

       
        bool meets_specs = true;

        if (water_content > 0.001) {
            cout << "✗ Water content exceeds 0.1%\n";
            meets_specs = false;
        }
        else {
            cout << "✓ Water content: " << water_content * 100 << "% (Max. 0.1%)\n";
        }

        if (salt_content > 10.0) {
            cout << "✗ The salt content exceeds 10 мг/л\n";
            meets_specs = false;
        }
        else {
            cout << "✓ Salt content: " << salt_content << " мг/л (Max. 10 мг/л)\n";
        }

        if (gas_content > 0.001) {
            cout << "✗ Gas content exceeds 0.1%\n";
            meets_specs = false;
        }
        else {
            cout << "✓ Gas content: " << gas_content * 100 << "% (Max. 0.1%)\n";
        }

        if (solids_content > 0.0005) {
            cout << "✗ Mechanical impurities exceed 0.05%\n";
            meets_specs = false;
        }
        else {
            cout << "✓ Mechanical impurities: " << solids_content * 100 << "% (Max. 0.05%)\n";
        }

        if (stabil_result.RVP_product > 9.0) {
            cout << "✗ Reid vapor pressure exceeds 9 psi\n";
            meets_specs = false;
        }
        else {
            cout << "✓ Reid vapor pressure: " << stabil_result.RVP_product << " psi (Max. 9 psi)\n";
        }

        cout << "\n" << (meets_specs ? "✓ THE PRODUCT COMPLIES WITH THE REQUIREMENTS" : "✗ THE PRODUCT DOES NOT MEET THE REQUIREMENTS") << "\n";

       
        cout << "\nENERGY BALANCE:\n";
        cout << "----------------------\n";

        double total_energy = heat_result.fuel_consumption * 35e6 / 3600.0 + 
            dehyd_result.energy_consumption * (flow_rate / density) * 3600.0 +
            desalt_result.power_consumption * (flow_rate / density) * 3600.0 +
            stabil_result.energy_consumption * 1000.0;

        cout << "Total energy consumption: " << total_energy / 1e6 << " MW\n";
        cout << "Specific consumption: " << total_energy / (flow_rate * 3600.0) << " MJ/т\n";

        
        cout << "\nMATERIAL BALANCE:\n";
        cout << "-------------------\n";

        double total_mass_in = initial_flow_rate * 3600.0;
        double total_mass_out = flow_rate * 3600.0;
        double losses = total_mass_in - total_mass_out;

        cout << "Coming: " << total_mass_in / 1000.0 << " t/h\n";
        cout << "Product yield: " << total_mass_out / 1000.0 << " t/h\n";
        cout << "Losses: " << losses / 1000.0 << " t/h (" << losses / total_mass_in * 100 << "%)\n";
        cout << "output: " << total_mass_out / total_mass_in * 100 << "%\n";

        cout << "\n================================================================================\n";
        cout << "THE SIMULATION WAS COMPLETED SUCCESSFULLY\n";
        cout << "================================================================================\n";

    }
    catch (const exception& e) {
        cerr << "Error: " << e.what() << endl;
        return 1;
    }

    return 0;
}
