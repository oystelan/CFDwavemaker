#ifndef Utils_H
#define Utils_H

#include "Irregular.h"
#include <sstream>

#if defined(SWD_enable)
#include "SpectralWaveData.h"

// Spectral wave properties derived from an SWD object by sampling the surface
// elevation along one periodic length in space and recovering the spectral
// amplitudes via a DFT. Currently supports shape 1 (long-crested) only.
struct SwdSpectralProps {
    double m0 = 0.0;   // 0th spectral moment (variance)
    double m1 = 0.0;   // 1st spectral moment
    double m2 = 0.0;   // 2nd spectral moment
    double Hs = 0.0;   // Significant wave height = 4*sqrt(m0)
    double Tp = 0.0;   // Peak period
    double T1 = 0.0;   // First-moment period = 2*pi*m0/m1
    double T2 = 0.0;   // Zero-crossing period = 2*pi*sqrt(m0/m2)
    bool valid = false;
};

// Compute spectral properties from an initialized SWD object.
// `gravity` and `depth` are used for the linear dispersion relation
// omega^2 = g*k*tanh(k*h). Pass depth <= 0 for deep water.
SwdSpectralProps compute_swd_spectral_properties(SpectralWaveData* swd,
                                                 double gravity, double depth);
#endif

// Ramp class contains various ramp functions.
//
// Two parts are ramped separately (v3.8.2): the WAVES (time ramps plus the
// spatial x/y ramps) and the CURRENT (time ramps only: the [current data]
// field and the uniform Doppler current of 'current' under [wave input
// irregular]). In [ramps] the plain time_rampup / time_rampdown apply to
// both parts; time_rampup_wave / time_rampdown_wave and time_rampup_current
// / time_rampdown_current override them for one part. resolve() turns the
// parsed keywords into the two sets below; ramp() is the wave ramp and
// ramp_current() the current ramp. The level of [current data] is never
// ramped.
class Ramp {
private:
	double ramp1d(double x, double xstart, double xend, bool inv);
public:
	int timeramp, xramp, yramp; // logical operators for switching on and of rampfunctions
	// wave part (after resolve())
	double time_rampup_start, time_rampup_end, time_rampdown_start, time_rampdown_end;
	double x_rampup_start, x_rampup_end, x_rampdown_start, x_rampdown_end;
	double y_rampup_start, y_rampup_end, y_rampdown_start, y_rampdown_end;
	bool ramp_init = false;
	bool ramp_init_time_up = false;
	bool ramp_init_time_down = false;
	bool ramp_init_x_up = false;
	bool ramp_init_x_down = false;
	bool ramp_init_y_up = false;
	bool ramp_init_y_down = false;
	// current part (after resolve())
	bool cur_time_up = false, cur_time_down = false;
	double cur_rampup_start = 0., cur_rampup_end = 0.;
	double cur_rampdown_start = 0., cur_rampdown_end = 0.;
	// as parsed: the plain keywords and the per-part overrides
	bool plain_up = false, plain_down = false;
	double plain_up_start = 0., plain_up_end = 0., plain_down_start = 0., plain_down_end = 0.;
	bool wave_up_given = false, wave_down_given = false;
	double wave_up_start = 0., wave_up_end = 0., wave_down_start = 0., wave_down_end = 0.;
	bool cur_up_given = false, cur_down_given = false;
	double cur_up_start = 0., cur_up_end = 0., cur_down_start = 0., cur_down_end = 0.;

	// fill the wave and current sets from the parsed keywords
	void resolve();
	// wave ramp: time ramps and spatial ramps, 1 without a [ramps] section
	double ramp(double time, double x, double y);
	// current ramp: time ramps only, 1 without a [ramps] section
	double ramp_current(double time) const;
	// the times where ramp_current() changes slope (sorted, unique)
	std::vector<double> current_breakpoints() const;
	bool current_ramped() const { return cur_time_up || cur_time_down; }
	// Exact zeros of the time ramps (v3.8.2): the wave field is identically
	// zero up to the wave rampup start and from the wave rampdown end, the
	// current likewise. The kinematics short-circuit there and the lsgrid
	// fill is skipped (and jumped to the start when it arrives).
	bool wave_is_zero(double t) const {
		if (!ramp_init) return false;
		return (ramp_init_time_up && t <= time_rampup_start)
			|| (ramp_init_time_down && t >= time_rampdown_end);
	}
	bool current_is_zero(double t) const {
		if (!ramp_init) return false;
		return (cur_time_up && t <= cur_rampup_start)
			|| (cur_time_down && t >= cur_rampdown_end);
	}
	// the time up to which the waves are zero (-inf without a rampup)
	double wave_start() const {
		return (ramp_init && ramp_init_time_up) ? time_rampup_start : -1e300;
	}
};

int dirExists(const char* const path);

void createDirectory(std::string sPath);
std::string get_current_dir();

#endif
