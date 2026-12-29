#include <cassert>
#include <sstream>
#include <iomanip>
#include <functional>
#include <filesystem>

#include "Vec.hh"
#include "particle.h"
#include "fcache.h"
#include "root_finding.h"
#include "newton_solver.h"
#include "nlopt.hpp"

using namespace std;
using namespace Unit;

const double particle::mp = 0.93827 * GeV;
particle::particle() :
  A(1), Z(1),
  polarity(-1), B0(5 * nT), indexA(1), indexB(1), D0(5 * 1e22 * cm * cm / sec), rigidity0(1 * GeV / e), rk(3 * GeV / e / rigidity0),
  Bn(B0 * AU * AU / 1.35883),
  r(AU), theta(90*deg + 1e-10), phi(1e-10), hcs(Wind(), "")
  {}

particle::particle(const map<string, docopt::value>& args) :
  A(args.at("--A").asLong()), Z(args.at("--Z").asLong()),
  A_drift_gc(atof(args.at("--A-drift-gc").asString().c_str())),
  A_drift_HCS(atof(args.at("--A-drift-HCS").asString().c_str())),
  rin(atof(args.at("--rin").asString().c_str()) * AU),
  polarity(args.at("--polarity").asLong()), B0(stod(args.at("--B0").asString()) * nT), indexA(stod(args.at("--indexA").asString())), indexB(stod(args.at("--indexB").asString())), D0(stod(args.at("--D0").asString()) * 1e22 * cm * cm / sec), rigidity0(stod(args.at("--R0").asString()) * GeV / e), rk(3 * GeV / e / rigidity0),
  Bn(B0 * AU * AU / 1.35883),
  r(AU), theta(90*deg + 1e-6), phi(1e-10), hcs(Wind(), args.at("--hcs-table").asString())
{}

particle::~particle() {}

double particle::Wind(double r, double theta, double phi, double angle) const{
  double value;
    if (0. <= theta && theta <= pi / 2.) {
      value = (1.475 - 0.4 * tanh(6.8 * ((theta - pi / 2) + (15 * deg + angle)))) * (3.5 / 5. - 1.5 / 5. * tanh((r - 90 * AU) / 1.2 / AU));
    } else if (pi / 2. < theta && theta <= pi) {
      value = (1.475 + 0.4 * tanh(6.8 * ((theta - pi / 2) - (15 * deg + angle)))) * (3.5 / 5. - 1.5 / 5. * tanh((r - 90 * AU) / 1.2 / AU));
    }
    return  value * 400 * (km / sec);
}

double particle::Wind() const {
  return Wind(r, theta, phi, HCS::angle);
}

double particle::Heav() {
  theta_s = hcs.Theta_S(r, phi);
  double value;
  if (theta <= theta_s)
    value = 1.;
  else if (theta_s < theta)
    value = -1.;

  return value;
  return value;
}

double particle::B_r(double r, double theta, double heaviside) const {
  return Bn / r / r * heaviside * polarity;
}

double particle::B_p(double r, double theta, double heaviside) const {
  return - Bn / r * HCS::Omega * sin(theta) * heaviside * polarity / Vs;
}

double particle::Kpara0() const { // parallel diffusion coefficient at the earth
  const double r0 = fabs(rigidity) / rigidity0;
  const double m = 3;
  return D0 * V_p / c_speed * pow(r0, indexA)
    * pow((pow(r0, m) + pow(rk, m)) / (1 + pow(rk, m)), (indexB - indexA) / m);
}

double f_perp_t(double theta) { // normalized; equal to half of the paper
  if (theta > pi / 2) theta = pi - theta;
  return 1.0 - 0.5 * tanh(8 * (theta - pi / 2 + 35 * deg));
}

void particle::K(double r, double theta, double heaviside, double kpara, double& B, double& krr, double& ktt, double& kpp, double& krp) const {
  double Br = B_r(r, theta, heaviside);
  double Bp = B_p(r, theta, heaviside);
  B = sqrt(Br * Br + Bp * Bp);

  kpara *= B0 / B;
  double k_perp_r = 0.02 * kpara;
  double k_perp_t = k_perp_r * f_perp_t(theta) * 2; // The paper is using 2 times of the normalized f factor.

  double sin_psi = Bp / B,
         cos_psi = Br / B;

  krr = cos_psi * cos_psi * kpara + sin_psi * sin_psi * k_perp_r;
  kpp = cos_psi * cos_psi * k_perp_r + sin_psi * sin_psi * kpara;
  krp = sin_psi * cos_psi * (k_perp_r - kpara);

  ktt = k_perp_t;
}

void particle::K(double r, double theta, double heaviside, double kpara, double& krr, double& ktt, double& kpp, double& krp) const {
  double B;
  K(r, theta, heaviside, kpara, B, krr, ktt, kpp, krp);
}

void particle::coord_trans(double krr, double ktt, double kpp, double krp, double& dwr, double& dwt, double& dwp) const {
  double mrr = sqrt(2 * krr - 2 * krp * krp / kpp);
  double mrp = sqrt(2) * krp / sqrt(kpp);
  double mtt = sqrt(2 * ktt) / r;
  double mpp = sqrt(2 * kpp) / r / sin(theta);

  dwr = mrr * dwr + mrp * dwp;
  dwt = mtt * dwt;
  dwp = mpp * dwp;
}

bool particle::set_radial_cap(const std::string& mode) {
  if (mode == "off") radial_cap = RadialCap::Off;
  else if (mode == "first") radial_cap = RadialCap::First;
  else if (mode == "all") radial_cap = RadialCap::All;
  else return false;
  return true;
}

void particle::step(const string& logname, int max_step) {
  if (!fix_seed) {
    random_device rd;
    seed = rd();
  }
  mt19937 gen(seed);
  double mean = 0.0;
  double dev = 1.0;
  std::normal_distribution<double> dist(mean, dev);

  available = false;
  double record_T = 0.;

  // theta = 1e-3;
  const double dh = 1e-3;
  const double h = 1 + dh;
  Dt = 0;
  double drift = 0;
  double Vdr_gc = 0, Vdt_gc = 0, Vdp_gc = 0;
  double Vkrr = 0, Vkrp = 0;
  double Vdr_HCS = 0, Vdt_HCS = 0, Vdp_HCS = 0;
  double Rg, Vns, d_HCS;
  double dr,dtheta,dphi,dEk,dwr,dwt,dwp;
  double dr2V_dr;
  double krr, ktt, kpp, krp;
  double krr_dr, ktt_dr, kpp_dr, krp_dr;
  double krr_dt, ktt_dt, kpp_dt, krp_dt;
  int nflect = 0;
  int iter = 0;
  double Vdr_gc_avg = 0;
  int n_Vdr_gc = 0;

  double rmax = r;
  double outward_bound = 2 * rmax;
  bool force_outward = false;

  std::ofstream logfile;
  if (!logname.empty()) {
    ostringstream osname;
    filesystem::path lname(logname);
    osname << "s" << seed << "_" << lname.filename().string();
    logfile.open(lname.parent_path() / osname.str());
  }

  if (logfile.is_open())
     logfile << "t[month],nflect,force_outward,rmax[AU],r[AU],theta[rad],phi[rad],Ek[GeV],dEk[GeV],Vs[km/s],heav,drift[km/s],Vdr_gc[km/s],Vdt_gc[km/s],Vdp_gc[km/s],Vdr_HCS[km/s],Vdt_HCS[km/s],Vdp_HCS[km/s],d_HCS[AU],Rg[AU],dwr[AU],dwt[rad],dwp[rad],dr[AU],dtheta[rad],dphi[rad]" << endl;
  auto write_log = [&]() {
    if (logfile.is_open())
      logfile << Dt/day/30.
        << "," << nflect << "," << force_outward << "," << rmax/AU
        << "," << r/AU << "," << theta << "," << phi << "," << Ek/GeV << "," << dEk/GeV
        << "," << Vs / (km/sec)
        << "," << heaviside << "," << drift/(km/sec)
        << "," << Vdr_gc/(km/sec) << "," << Vdt_gc/(km/sec) << "," << Vdp_gc/(km/sec)
        << "," << Vdr_HCS/(km/sec) << "," << Vdt_HCS/(km/sec) << "," << Vdp_HCS/(km/sec)
        << "," << d_HCS/AU << "," << Rg/AU
        << "," << dwr/AU << "," << dwt << "," << dwp
        << "," << dr/AU << "," << dtheta << "," << dphi
        << endl;
  };

  while (r<boundary) {//theta<pi/2
    if (max_step > 0 && iter >= max_step) break;
    ++iter;

    if (r > rmax) rmax = r;
    if (r > outward_bound) force_outward = false;

    double E = Ek + A * mp;
    double p2 = E * E - A * mp * A * mp;
    M_p = sqrt(p2);
    rigidity = M_p / (Z * e);
    V_p = M_p / E * c_speed;
    Vs = Wind();

    // std::cout << "Mp:  " << r << "  " << M_p/GeV << "  " << Ek/GeV << "  " << mp/GeV << std::endl;
    // getchar();

    heaviside = Heav();
    double kpara = Kpara0();

    double B = 0;
    K(r, theta, heaviside, kpara, B, krr, ktt, kpp, krp);
    K(r * h, theta, heaviside, kpara, krr_dr, ktt_dr, kpp_dr, krp_dr);
    K(r, theta * h, heaviside, kpara, krr_dt, ktt_dt, kpp_dt, krp_dt);

    double dr2krr_dr = (r * r * h * h * krr_dr - r * r * krr) / r / dh;
    double dstktt_dt = (sin(theta * h) * ktt_dt - sin(theta) * ktt) / theta / dh;
    double dkrp_dp = 0,
           dkpp_dp = 0;
    double drkrp_dr = (r * h * krp_dr - r * krp) / r / dh;

    double gamma = r * HCS::Omega * sin(theta) / Vs;

    //cout << M_p << " " << V_p << " " << r / AU << " " << B0 << " " << Bn << " " << Z << " " << e << endl;
    drift = 2 * M_p * V_p * r / (3 * Z * e * Bn) * heaviside * polarity * A_drift_gc;
    Vdr_gc = drift / pow(1 + gamma * gamma, 2.) * (- gamma ) / tan(theta);
    Vdt_gc = drift / pow(1 + gamma * gamma, 2.) *  (2 + gamma * gamma) * gamma;
    Vdp_gc = drift / pow(1 + gamma * gamma, 2.) * gamma * gamma / tan(theta);

    double kmax = fmax(fmax(fmax(krr, ktt), kpp), krp);
    dt = fmax(500 * Unit::sec, kmax / c_speed / c_speed);
    if (force_outward) {
      n_Vdr_gc++;
      Vdr_gc_avg = Vdr_gc_avg * (n_Vdr_gc - 1) / n_Vdr_gc + Vdr_gc / n_Vdr_gc;
      double v_crit = fmin(c_speed, fmax(fabs(3 * Vdr_gc_avg), 8000 * km / sec)); // using the larger value of Vdr_gc_avg and ten times of solar wind velocity as criticle propagation velocity.
      dt = fmin(kpara * B0 / B / v_crit / v_crit, dt); // In outward mode, set the propagation velocity to be average value of Vdr_gc to avoid the particle catched by the drift (drift velocity in the inner region is larger than the solar wind).
    }

    Dt += dt;

    Vns = 0.;
    Rg = fabs(rigidity / (B * c_speed));
    d_HCS = hcs.get_raw_distance(r, theta);
    if (d_HCS < 2 * Rg) {
      hcs.resolution = 0.001 * Rg;
      d_HCS = fabs(hcs.get_distance(r, theta, phi));
      if(d_HCS < 2*Rg)
        Vns = (0.457 - 0.412 * d_HCS / Rg + 0.0915 * d_HCS * d_HCS / Rg / Rg) * V_p * polarity * (Z > 0 ? 1 : -1) * A_drift_HCS;//
  
      double Vrx = r * sin(theta_s) * HCS::Omega;
      double Vtx = - tan(HCS::angle) * sin(theta_s) * cos(hcs.phi0(r, phi)) * (hcs.Vs_eq * hcs.Vs_eq + Vrx * Vrx) / hcs.Vs_eq;
      double Vpx = hcs.Vs_eq;
      double Vtot = sqrt(Vrx * Vrx + Vtx * Vtx + Vpx * Vpx);
  
      Vdr_HCS = Vrx / Vtot * Vns;
      Vdt_HCS = Vtx / Vtot * Vns;
      Vdp_HCS = Vpx / Vtot * Vns;
    } else
      Vdr_HCS = Vdt_HCS = Vdp_HCS = 0;

    double Vdr = Vdr_gc + Vdr_HCS;
    double Vdt = Vdt_gc + Vdt_HCS;
    double Vdp = Vdp_gc + Vdp_HCS;

    dwr = dist(gen) * sqrt(dt);
    dwt = dist(gen) * sqrt(dt);
    dwp = dist(gen) * sqrt(dt);


    coord_trans(krr, ktt, kpp, krp, dwr, dwt, dwp);

    if (force_outward && dwr < 0) {
      dwr = -dwr;
      dwt = -dwt;
      dwp = -dwp;
    }

    dr = - (Vs + Vdr
            - 1 / r / r * dr2krr_dr
            - 1 / r / sin(theta) * dkrp_dp
            ) * dt
            + dwr;

    // Limit the outward proposal before using its endpoint in the energy update.
    // Keep the local diffusion timestep and inward proposals unchanged.
    if ((radial_cap == RadialCap::All || (radial_cap == RadialCap::First && iter == 1))
        && dr > c_speed * dt)
      dr = c_speed * dt;

    dtheta = - (Vdt
                - 1 / r / sin(theta) * dstktt_dt
                ) / r * dt
                + dwt;

    dphi = - (Vdp
              - 1 / r / sin(theta) * dkpp_dp
              - 1 / r * drkrp_dr
              ) / (r * sin(theta)) * dt
              + dwp;

    // A negative radius represents the antipode. Fold its magnitude before
    // deciding whether the endpoint also needs the inner-boundary reflection.
    const double proposed_r = r + dr;
    const bool crossed_origin = proposed_r < 0.;
    double r_next = fabs(proposed_r);
    const bool reflected = r_next < rin;
    if (reflected)
      r_next = 2 * rin - r_next;

    // Use the same radial endpoint for energy and position. Keep the original
    // increment on normal steps to avoid cancellation when dr is small.
    const double radial_change = crossed_origin || reflected ? r_next - r : dr;
    if (fabs(radial_change) > 1e-12 * AU) {
      const double vs_next = Wind(r_next, theta, phi, HCS::angle);
      dr2V_dr = (r_next * r_next * vs_next - r * r * Vs) / radial_change;
    } else {
      // A crossing or reflection can return to the starting radius.
      const double r_fd = r * h;
      const double vs_fd = Wind(r_fd, theta, phi, HCS::angle);
      dr2V_dr = (r_fd * r_fd * vs_fd - r * r * Vs) / (r * dh);
    }
    const double scale = fmax(r, r_next);
    dEk = dr2V_dr / 3 / scale / scale * p2 / E * dt;

    write_log();

    r = r_next;
    if (reflected) ++nflect;

    theta += dtheta;
    phi += dphi;
    if (crossed_origin) {
      theta = pi - theta;
      phi += pi;
    }
    Ek = fabs(Ek + dEk);

    if (theta < - pi || pi < theta)
      theta -= floor(theta / (2 * pi) + 0.5) * 2 * pi;
    if (theta < 0.) {
      theta = fabs(theta);
      phi += pi;
    }
    theta = fmin(fmax(theta, 1e-3), pi - 1e-3);

    if (phi < 0 || phi >= 2 * pi)
      phi -= floor(phi / (2 * pi)) * 2 * pi;
    if (false) {
      nflect = 0;
      n_Vdr_gc = 0;
      force_outward = true;
      outward_bound = 2 * rmax;
    }
  }

  double E = Ek + A * mp;
  double p2 = E * E - A * mp * A * mp;
  M_p = sqrt(p2);
  rigidity = M_p / (Z * e);

  // Compression can give a valid exit below the launch energy.
  available = std::isfinite(r) && r >= boundary && std::isfinite(Ek) && Ek > 0;

  write_log(); // Final state
}
