// [current data]: slowly varying current and level from an ocean-model
// netCDF file (NorKyst800 ZDEPTHS layout). See current.h for the rules.

#include "current.h"
#include "mpi_utils.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <deque>
#include <iostream>
#include <limits>
#include <sstream>

#if defined(NETCDF_enable)
#include <netcdf.h>
#endif

namespace {

const double NaN = std::numeric_limits<double>::quiet_NaN();
const double PI_ = 3.14159265358979323846;

inline bool valid(double v) { return !std::isnan(v); }

std::string lower(std::string s) {
	for (size_t i = 0; i < s.size(); i++)
		s[i] = (char)std::tolower((unsigned char)s[i]);
	return s;
}

// epoch seconds -> "YYYY-MM-DD HH:MM:SS" (UTC)
std::string fmt_epoch(double e) {
	time_t tt = (time_t)std::floor(e);
	struct tm tmv;
	gmtime_r(&tt, &tmv);
	char buf[96];
	snprintf(buf, sizeof buf, "%04d-%02d-%02d %02d:%02d:%02d",
		tmv.tm_year + 1900, tmv.tm_mon + 1, tmv.tm_mday,
		tmv.tm_hour, tmv.tm_min, tmv.tm_sec);
	return buf;
}

// UTC calendar date -> epoch seconds
double make_epoch(int Y, int M, int D, int h, int m, double s) {
	struct tm tmv;
	std::memset(&tmv, 0, sizeof tmv);
	tmv.tm_year = Y - 1900;
	tmv.tm_mon = M - 1;
	tmv.tm_mday = D;
	tmv.tm_hour = h;
	tmv.tm_min = m;
	tmv.tm_sec = 0;
	return (double)timegm(&tmv) + s;
}

// "yyyymmddHHMMSS" -> epoch; false if malformed
bool parse_t0(const std::string& s, double& epoch) {
	if (s.size() != 14) return false;
	for (char c : s) if (!std::isdigit((unsigned char)c)) return false;
	int Y = std::atoi(s.substr(0, 4).c_str());
	int M = std::atoi(s.substr(4, 2).c_str());
	int D = std::atoi(s.substr(6, 2).c_str());
	int h = std::atoi(s.substr(8, 2).c_str());
	int m = std::atoi(s.substr(10, 2).c_str());
	int sec = std::atoi(s.substr(12, 2).c_str());
	if (M < 1 || M > 12 || D < 1 || D > 31 || h > 23 || m > 59 || sec > 60)
		return false;
	epoch = make_epoch(Y, M, D, h, m, sec);
	return true;
}

// CF time units "<unit> since <date>[ <time>][Z| +00:00]" -> seconds per
// unit and reference epoch. Units: seconds, minutes, hours, days.
bool parse_time_units(const std::string& units, double& unit_s,
	double& ref_epoch, std::string& why) {
	std::istringstream ss(units);
	std::string unit, since, date, clock, tz;
	ss >> unit >> since >> date;
	ss >> clock;
	ss >> tz;
	unit = lower(unit);
	if (lower(since) != "since") {
		why = "expected '<unit> since <date>', got \"" + units + "\"";
		return false;
	}
	if (unit == "seconds" || unit == "second" || unit == "sec" || unit == "s")
		unit_s = 1.;
	else if (unit == "minutes" || unit == "minute" || unit == "min")
		unit_s = 60.;
	else if (unit == "hours" || unit == "hour" || unit == "hr" || unit == "h")
		unit_s = 3600.;
	else if (unit == "days" || unit == "day" || unit == "d")
		unit_s = 86400.;
	else {
		why = "unsupported time unit '" + unit + "' (seconds, minutes, hours or days)";
		return false;
	}
	// ISO forms: "1970-01-01T00:00:00Z" has the clock glued to the date
	size_t tpos = date.find('T');
	if (tpos != std::string::npos) {
		tz = clock;
		clock = date.substr(tpos + 1);
		date = date.substr(0, tpos);
	}
	if (!clock.empty() && clock.back() == 'Z') clock.pop_back();
	int Y = 0, M = 1, D = 1, hh = 0, mm = 0;
	double sec = 0.;
	if (sscanf(date.c_str(), "%d-%d-%d", &Y, &M, &D) != 3) {
		why = "could not parse the reference date in \"" + units + "\"";
		return false;
	}
	if (!clock.empty() && sscanf(clock.c_str(), "%d:%d:%lf", &hh, &mm, &sec) < 2) {
		why = "could not parse the reference time in \"" + units + "\"";
		return false;
	}
	ref_epoch = make_epoch(Y, M, D, hh, mm, sec);
	if (!tz.empty() && tz != "Z" && tz != "+00:00" && tz != "+0000"
			&& tz != "UTC" && tz != "+00") {
		// a non-UTC reference offset: apply it (sign convention: the
		// reference instant is local = UTC + offset)
		int oh = 0, om = 0;
		char sign = tz[0];
		if ((sign == '+' || sign == '-')
				&& sscanf(tz.c_str() + 1, "%d:%d", &oh, &om) >= 1) {
			double off = oh * 3600. + om * 60.;
			ref_epoch += (sign == '+') ? -off : off;
		}
		else {
			why = "unrecognised time-zone suffix '" + tz + "' in \"" + units + "\"";
			return false;
		}
	}
	return true;
}

// WGS84 geographic -> UTM (zone, northern hemisphere unless lat < 0),
// standard transverse-Mercator series (Snyder 1987, eqs. 8-9 to 8-15).
// Accurate to about a millimetre within the zone, which is far below the
// 800 m source resolution.
void utm_forward(double lat_deg, double lon_deg, int zone,
	double& easting, double& northing) {
	const double a = 6378137.0, f = 1.0 / 298.257223563, k0 = 0.9996;
	const double e2 = f * (2. - f), ep2 = e2 / (1. - e2);
	const double lat = lat_deg * PI_ / 180., lon = lon_deg * PI_ / 180.;
	const double lon0 = ((zone - 1) * 6. - 180. + 3.) * PI_ / 180.;
	const double sl = std::sin(lat), cl = std::cos(lat), tl = std::tan(lat);
	const double N = a / std::sqrt(1. - e2 * sl * sl);
	const double T = tl * tl, C = ep2 * cl * cl;
	double dlon = lon - lon0;
	while (dlon > PI_) dlon -= 2. * PI_;
	while (dlon < -PI_) dlon += 2. * PI_;
	const double A = dlon * cl;
	const double e4 = e2 * e2, e6 = e4 * e2;
	const double M = a * ((1. - e2 / 4. - 3. * e4 / 64. - 5. * e6 / 256.) * lat
		- (3. * e2 / 8. + 3. * e4 / 32. + 45. * e6 / 1024.) * std::sin(2. * lat)
		+ (15. * e4 / 256. + 45. * e6 / 1024.) * std::sin(4. * lat)
		- (35. * e6 / 3072.) * std::sin(6. * lat));
	const double A2 = A * A, A3 = A2 * A, A4 = A3 * A, A5 = A4 * A, A6 = A5 * A;
	easting = 500000. + k0 * N * (A + (1. - T + C) * A3 / 6.
		+ (5. - 18. * T + T * T + 72. * C - 58. * ep2) * A5 / 120.);
	northing = k0 * (M + N * tl * (A2 / 2. + (5. - T + 9. * C + 4. * C * C) * A4 / 24.
		+ (61. - 58. * T + T * T + 600. * C - 330. * ep2) * A6 / 720.));
	if (lat_deg < 0.) northing += 10000000.;
}

#if defined(NETCDF_enable)

// --- small netCDF helpers (all return false quietly; the caller reports) --

bool att_string(int ncid, int varid, const char* name, std::string& out) {
	nc_type t;
	size_t len = 0;
	if (nc_inq_att(ncid, varid, name, &t, &len) != NC_NOERR) return false;
	if (t != NC_CHAR && t != NC_STRING) return false;
	if (t == NC_CHAR) {
		std::vector<char> buf(len + 1, '\0');
		if (nc_get_att_text(ncid, varid, name, buf.data()) != NC_NOERR) return false;
		out.assign(buf.data(), strnlen(buf.data(), len));
		return true;
	}
	std::vector<char*> ptr(len, nullptr);
	if (nc_get_att_string(ncid, varid, name, ptr.data()) != NC_NOERR) return false;
	out = (len > 0 && ptr[0]) ? ptr[0] : "";
	nc_free_string(len, ptr.data());
	return true;
}

bool att_double(int ncid, int varid, const char* name, double& out) {
	nc_type t;
	size_t len = 0;
	if (nc_inq_att(ncid, varid, name, &t, &len) != NC_NOERR || len < 1) return false;
	if (t == NC_CHAR || t == NC_STRING) return false;
	std::vector<double> buf(len);
	if (nc_get_att_double(ncid, varid, name, buf.data()) != NC_NOERR) return false;
	out = buf[0];
	return true;
}

bool find_var(int ncid, const std::string& name, int& varid) {
	return !name.empty() && nc_inq_varid(ncid, name.c_str(), &varid) == NC_NOERR;
}

// read a whole variable (any rank) as doubles, applying _FillValue /
// missing_value (-> NaN) and scale_factor / add_offset
bool read_var_double(int ncid, int varid, std::vector<double>& out, size_t expect) {
	int nd = 0;
	if (nc_inq_varndims(ncid, varid, &nd) != NC_NOERR) return false;
	std::vector<int> dimids(nd);
	nc_inq_vardimid(ncid, varid, dimids.data());
	size_t n = 1;
	for (int d = 0; d < nd; d++) {
		size_t len;
		nc_inq_dimlen(ncid, dimids[d], &len);
		n *= len;
	}
	if (expect && n != expect) return false;
	out.assign(n, 0.);
	if (nc_get_var_double(ncid, varid, out.data()) != NC_NOERR) return false;
	double fill, miss, sc = 1., off = 0.;
	bool hf = att_double(ncid, varid, "_FillValue", fill);
	bool hm = att_double(ncid, varid, "missing_value", miss);
	att_double(ncid, varid, "scale_factor", sc);
	att_double(ncid, varid, "add_offset", off);
	for (size_t i = 0; i < n; i++) {
		double v = out[i];
		if ((hf && v == fill) || (hm && v == miss) || std::isnan(v) || std::fabs(v) > 1e30)
			out[i] = NaN;
		else
			out[i] = v * sc + off;
	}
	return true;
}

#endif // NETCDF_enable

} // namespace


// ------------------------------------------------------------------ load

Current::~Current() {
#if defined(NETCDF_enable)
	if (ncid_ >= 0) nc_close(ncid_);
#endif
	ncid_ = -1;
}

bool Current::load(const CurrentSettings& s, const double footprint[4],
	bool footprint_given, double (*h_local)(double, double)) {
	set_ = s;
	active_ = false;
	h_local_ = h_local;
#if defined(NETCDF_enable)
	if (ncid_ >= 0) { nc_close(ncid_); ncid_ = -1; }
#endif
#if !defined(NETCDF_enable)
	(void)footprint; (void)footprint_given;
	cfdwm_mpi::err() << "INPUTFILE ERROR: a [current data] section needs netCDF "
		"support, which this CFDwavemaker build does not have. Recompile with "
		"NETCDF_enable=1 (the default in make_openmp.mk / make_mpi.mk; needs "
		"libnetcdf, see nc-config --cflags --libs)." << std::endl;
	return false;
#else
	if (s.filename.empty()) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] needs 'filename <file.nc>'." << std::endl;
		return false;
	}
	if (!parse_t0(s.time_t0, epoch0_)) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] 'time_t0' must be "
			"yyyymmddHHMMSS (UTC), got '" << s.time_t0 << "'." << std::endl;
		return false;
	}
	if (!s.utm_zone_set || s.utm_zone < 1 || s.utm_zone > 60) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] needs 'utm_zone <1..60>' "
			"(the UTM zone of the domain frame)." << std::endl;
		return false;
	}
	const double rot = s.rotation * PI_ / 180.;
	cosr_ = std::cos(rot);
	sinr_ = std::sin(rot);

	if (!open_and_check(s.filename))
		return false;

	// coverage of t = 0
	if (epoch0_ < tfile_.front() - 1e-6 || epoch0_ > tfile_.back() + 1e-6) {
		std::ostringstream m;
		m << "INPUTFILE ERROR: [current data] the simulation start time_t0 = "
			<< fmt_epoch(epoch0_) << " UTC is not covered by " << s.filename
			<< ": ";
		if (epoch0_ < tfile_.front())
			m << "it is " << (tfile_.front() - epoch0_) << " s before the first slice ("
				<< fmt_epoch(tfile_.front()) << ").";
		else
			m << "it is " << (epoch0_ - tfile_.back()) << " s after the last slice ("
				<< fmt_epoch(tfile_.back()) << ").";
		cfdwm_mpi::err() << m.str() << std::endl;
		return false;
	}

	// first slice pair (t = 0); also defines the wet mask
	std::shared_ptr<const Pair> p;
	if (!load_pair(epoch0_, p))
		return false;
	{
		// surface wet mask from the first loaded slice (land is time
		// invariant; the bottom follows from NaN per level at query time).
		// NorKyst carries no land mask and h is 5 or 10 m on land, never
		// fill, so the fill values of the velocity define land, and h is
		// blanked there so 'preserve transport' never scales to a land h.
		wet_.assign(nx_ * ny_, 0);
		const Slice& s0 = p->s0;
		for (size_t n = 0; n < nx_ * ny_; n++) {
			wet_[n] = (valid(s0.u[n]) && valid(s0.v[n])) ? 1 : 0;
			if (!wet_[n]) h_[n] = NaN;
		}
	}
	std::atomic_store(&pair_, p);
	build_nearest();

	if (s.preserve == 1 && !has_h_) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] 'preserve transport' "
			"needs the source bottom depth variable '" << s.var_h
			<< "', which " << s.filename << " does not have." << std::endl;
		return false;
	}
	if (s.preserve == 1 && !h_local_) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] 'preserve transport' "
			"has no local depth to scale to." << std::endl;
		return false;
	}

	// box for the footprint mean (wave_CurrentMean and the report)
	mean_box_given_ = footprint_given;
	if (footprint_given) {
		for (int b = 0; b < 4; b++) mean_box_[b] = footprint[b];
	}
	else {
		mean_box_[0] = fxmin_; mean_box_[1] = fxmax_;
		mean_box_[2] = fymin_; mean_box_[3] = fymax_;
	}

	active_ = true;
	report();
	return true;
#endif
}

bool Current::open_and_check(const std::string& path) {
#if !defined(NETCDF_enable)
	(void)path;
	return false;
#else
	int rc = nc_open(path.c_str(), NC_NOWRITE, &ncid_);
	if (rc != NC_NOERR) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] cannot open '" << path
			<< "': " << nc_strerror(rc) << std::endl;
		return false;
	}
	// velocity variables and their dimensions
	if (!find_var(ncid_, set_.var_u, varid_u_) || !find_var(ncid_, set_.var_v, varid_v_)) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] velocity variables '"
			<< set_.var_u << "' / '" << set_.var_v << "' not found in " << path
			<< " (override with var_u / var_v)." << std::endl;
		return false;
	}
	int nd = 0;
	nc_inq_varndims(ncid_, varid_u_, &nd);
	if (nd != 4) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] '" << set_.var_u
			<< "' has " << nd << " dimensions; expected 4 (time, depth, Y, X)."
			<< std::endl;
		return false;
	}
	int dimids[4];
	nc_inq_vardimid(ncid_, varid_u_, dimids);
	char dname[4][NC_MAX_NAME + 1];
	size_t dlen[4];
	for (int d = 0; d < 4; d++) {
		nc_inq_dim(ncid_, dimids[d], dname[d], &dlen[d]);
	}
	nt_ = dlen[0]; nz_ = dlen[1]; ny_ = dlen[2]; nx_ = dlen[3];
	{
		int ndv = 0;
		nc_inq_varndims(ncid_, varid_v_, &ndv);
		int dv[4];
		if (ndv != 4) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] '" << set_.var_v
				<< "' must have the same 4 dimensions as '" << set_.var_u << "'." << std::endl;
			return false;
		}
		nc_inq_vardimid(ncid_, varid_v_, dv);
		for (int d = 0; d < 4; d++)
			if (dv[d] != dimids[d]) {
				cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] '" << set_.var_u
					<< "' and '" << set_.var_v << "' are on different grids (staggered "
					"u/v points are not supported; use the rho-point eastward/northward "
					"variables)." << std::endl;
				return false;
			}
	}
	if (nx_ < 2 || ny_ < 2 || nz_ < 1 || nt_ < 1) {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] degenerate grid in " << path
			<< " (nt=" << nt_ << ", nz=" << nz_ << ", ny=" << ny_ << ", nx=" << nx_ << ")." << std::endl;
		return false;
	}
	// native ROMS levels are refused
	const std::string zdim = lower(dname[1]);
	if (zdim == "s_rho" || zdim == "s_w") {
		cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] the vertical axis of '"
			<< set_.var_u << "' is '" << dname[1] << "' (native ROMS terrain-following "
			"levels). Only fixed depth levels are supported: use the ZDEPTHS product."
			<< std::endl;
		return false;
	}
	// depth levels
	{
		int vid;
		if (!find_var(ncid_, set_.var_depth, vid)) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] depth variable '"
				<< set_.var_depth << "' not found (the vertical dimension of '" << set_.var_u
				<< "' is '" << dname[1] << "'; override with var_depth)." << std::endl;
			return false;
		}
		std::vector<double> d;
		if (!read_var_double(ncid_, vid, d, nz_)) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] '" << set_.var_depth
				<< "' must have " << nz_ << " values (one per level of '" << set_.var_u
				<< "')." << std::endl;
			return false;
		}
		std::string pos;
		bool up = att_string(ncid_, vid, "positive", pos) && lower(pos) == "up";
		depth_.resize(nz_);
		for (size_t k = 0; k < nz_; k++)
			depth_[k] = up ? -d[k] : d[k];
		for (size_t k = 1; k < nz_; k++)
			if (!(depth_[k] > depth_[k - 1])) {
				cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] depth levels must "
					"increase downwards (positive down, shallowest first); got "
					<< depth_[k - 1] << " then " << depth_[k] << "." << std::endl;
				return false;
			}
	}
	// time axis
	{
		int vid;
		if (!find_var(ncid_, dname[0], vid) && !find_var(ncid_, "time", vid)) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] no time variable found "
				"(dimension '" << dname[0] << "')." << std::endl;
			return false;
		}
		varid_time_ = vid;
		std::string units;
		if (!att_string(ncid_, vid, "units", units)) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] the time variable has "
				"no 'units' attribute (\"<unit> since <date>\")." << std::endl;
			return false;
		}
		double unit_s, ref;
		std::string why;
		if (!parse_time_units(units, unit_s, ref, why)) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] time units: " << why << std::endl;
			return false;
		}
		std::vector<double> tv;
		if (!read_var_double(ncid_, vid, tv, nt_)) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] cannot read the time axis." << std::endl;
			return false;
		}
		tfile_.resize(nt_);
		for (size_t n = 0; n < nt_; n++)
			tfile_[n] = ref + tv[n] * unit_s;
		for (size_t n = 1; n < nt_; n++)
			if (!(tfile_[n] > tfile_[n - 1])) {
				cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] the time axis is not "
					"strictly increasing (slices " << n - 1 << ", " << n << ")." << std::endl;
				return false;
			}
	}
	// grid mapping (reported; the coordinates come from lon/lat)
	{
		std::string gm;
		mapping_report_ = "none (no grid_mapping attribute on " + set_.var_u + ")";
		if (att_string(ncid_, varid_u_, "grid_mapping", gm)) {
			int gid;
			std::string name, proj;
			if (find_var(ncid_, gm, gid)) {
				att_string(ncid_, gid, "grid_mapping_name", name);
				if (!att_string(ncid_, gid, "proj4", proj))
					if (!att_string(ncid_, gid, "proj4string", proj))
						att_string(ncid_, gid, "proj4_string", proj);
				mapping_report_ = gm + (name.empty() ? "" : " (" + name + ")")
					+ (proj.empty() ? "" : ", proj4 \"" + proj + "\"");
			}
			else
				mapping_report_ = gm + " (named by grid_mapping but no such variable)";
		}
	}
	// lon / lat coordinate arrays: from the 'coordinates' attribute, else
	// the usual names. 2D (Y, X) or 1D (X) + 1D (Y).
	{
		std::vector<std::string> cand_lon, cand_lat;
		std::string coords;
		if (att_string(ncid_, varid_u_, "coordinates", coords)) {
			std::istringstream ss(coords);
			std::string tok;
			while (ss >> tok) {
				int vid;
				std::string units;
				if (find_var(ncid_, tok, vid) && att_string(ncid_, vid, "units", units)) {
					units = lower(units);
					if (units.find("degrees_east") != std::string::npos
							|| units.find("degree_east") != std::string::npos)
						cand_lon.push_back(tok);
					else if (units.find("degrees_north") != std::string::npos
							|| units.find("degree_north") != std::string::npos)
						cand_lat.push_back(tok);
				}
			}
		}
		cand_lon.push_back("lon"); cand_lon.push_back("longitude"); cand_lon.push_back("lon_rho");
		cand_lat.push_back("lat"); cand_lat.push_back("latitude"); cand_lat.push_back("lat_rho");
		int lon_id = -1, lat_id = -1;
		for (const std::string& c : cand_lon) if (find_var(ncid_, c, lon_id)) break; else lon_id = -1;
		for (const std::string& c : cand_lat) if (find_var(ncid_, c, lat_id)) break; else lat_id = -1;
		if (lon_id < 0 || lat_id < 0) {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] no lon/lat coordinate "
				"arrays found in " << path << " (looked at the 'coordinates' attribute "
				"of " << set_.var_u << ", then lon/latitude names). Grid mapping found: "
				<< mapping_report_ << ". Only WGS84 lon/lat arrays mapped to UTM zone "
				<< set_.utm_zone << " are supported; add lon/lat to the file." << std::endl;
			return false;
		}
		std::vector<double> lon, lat;
		int nlon = 0, nlat = 0;
		nc_inq_varndims(ncid_, lon_id, &nlon);
		nc_inq_varndims(ncid_, lat_id, &nlat);
		std::vector<double> lon2(nx_ * ny_), lat2(nx_ * ny_);
		if (nlon == 2 && nlat == 2) {
			if (!read_var_double(ncid_, lon_id, lon2, nx_ * ny_)
					|| !read_var_double(ncid_, lat_id, lat2, nx_ * ny_)) {
				cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] lon/lat arrays do not "
					"match the (Y, X) size of " << set_.var_u << "." << std::endl;
				return false;
			}
		}
		else if (nlon == 1 && nlat == 1) {
			if (!read_var_double(ncid_, lon_id, lon, nx_) || !read_var_double(ncid_, lat_id, lat, ny_)) {
				cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] 1D lon/lat must have "
					"the X and Y lengths of " << set_.var_u << "." << std::endl;
				return false;
			}
			for (size_t j = 0; j < ny_; j++)
				for (size_t i = 0; i < nx_; i++) {
					lon2[j * nx_ + i] = lon[i];
					lat2[j * nx_ + i] = lat[j];
				}
		}
		else {
			cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] lon/lat arrays must both "
				"be 2D (Y, X) or both 1D." << std::endl;
			return false;
		}
		xd_.resize(nx_ * ny_);
		yd_.resize(nx_ * ny_);
		gam_.resize(nx_ * ny_);
		fxmin_ = fymin_ = 1e300;
		fxmax_ = fymax_ = -1e300;
		const double lon0 = (set_.utm_zone - 1) * 6. - 180. + 3.;   // central meridian
		for (size_t n = 0; n < nx_ * ny_; n++) {
			if (!valid(lon2[n]) || !valid(lat2[n])) {
				cfdwm_mpi::err() << "INPUTFILE ERROR: [current data] lon/lat contain fill "
					"values; the coordinate arrays must be complete." << std::endl;
				return false;
			}
			double E, N;
			utm_forward(lat2[n], lon2[n], set_.utm_zone, E, N);
			// meridian convergence: true north -> UTM grid north,
			// gamma = dl sin(phi) [1 + dl^2 cos^2(phi) (1 + 3 eta^2) / 3] with
			// eta^2 = e'^2 cos^2(phi) (the first-order dl sin(phi) alone is
			// 0.003 deg off at 5 deg from the central meridian)
			double dl = lon2[n] - lon0;
			while (dl > 180.) dl -= 360.;
			while (dl < -180.) dl += 360.;
			dl *= PI_ / 180.;
			const double phi = lat2[n] * PI_ / 180.;
			const double cph = std::cos(phi), sph = std::sin(phi);
			const double ep2 = 0.00673949674228;   // WGS84 e'^2
			const double eta2 = ep2 * cph * cph;
			gam_[n] = dl * sph * (1. + dl * dl * cph * cph * (1. + 3. * eta2) / 3.);
			const double dx = E - set_.x_shift, dy = N - set_.y_shift;
			xd_[n] = dx * cosr_ + dy * sinr_;
			yd_[n] = -dx * sinr_ + dy * cosr_;
			fxmin_ = std::min(fxmin_, xd_[n]); fxmax_ = std::max(fxmax_, xd_[n]);
			fymin_ = std::min(fymin_, yd_[n]); fymax_ = std::max(fymax_, yd_[n]);
		}
	}
	build_affine();
	// optional: bottom depth, land mask, level
	{
		int vid;
		has_h_ = false;
		h_.assign(nx_ * ny_, NaN);
		if (find_var(ncid_, set_.var_h, vid)) {
			std::vector<double> hv;
			if (read_var_double(ncid_, vid, hv, nx_ * ny_)) {
				h_ = hv;
				has_h_ = true;
			}
			else
				cfdwm_mpi::err() << "WARNING: [current data] '" << set_.var_h
					<< "' is not a (Y, X) field; ignored." << std::endl;
		}
		int mid;
		if (find_var(ncid_, "mask_rho", mid) || find_var(ncid_, "mask", mid)) {
			std::vector<double> mv;
			if (read_var_double(ncid_, mid, mv, nx_ * ny_)) {
				// land in the mask: no bottom depth either
				for (size_t n = 0; n < nx_ * ny_; n++)
					if (!(mv[n] > 0.5)) h_[n] = NaN;
			}
		}
		has_zeta_ = false;
		varid_zeta_ = -1;
		if (set_.use_level) {
			if (find_var(ncid_, set_.var_zeta, varid_zeta_)) {
				int ndz = 0;
				nc_inq_varndims(ncid_, varid_zeta_, &ndz);
				if (ndz == 3)
					has_zeta_ = true;
				else
					cfdwm_mpi::err() << "WARNING: [current data] '" << set_.var_zeta
						<< "' is not (time, Y, X); the level is ignored." << std::endl;
			}
			else
				cfdwm_mpi::err() << "WARNING: [current data] level variable '" << set_.var_zeta
					<< "' not found; wave_CurrentElev() returns level_shift only." << std::endl;
		}
	}
	// fill / packing attributes of the time-dependent fields
	fill_u_set_ = att_double(ncid_, varid_u_, "_FillValue", fill_u_)
		|| att_double(ncid_, varid_u_, "missing_value", fill_u_);
	fill_v_set_ = att_double(ncid_, varid_v_, "_FillValue", fill_v_)
		|| att_double(ncid_, varid_v_, "missing_value", fill_v_);
	att_double(ncid_, varid_u_, "scale_factor", scale_u_);
	att_double(ncid_, varid_u_, "add_offset", off_u_);
	att_double(ncid_, varid_v_, "scale_factor", scale_v_);
	att_double(ncid_, varid_v_, "add_offset", off_v_);
	if (has_zeta_) {
		fill_zeta_set_ = att_double(ncid_, varid_zeta_, "_FillValue", fill_zeta_)
			|| att_double(ncid_, varid_zeta_, "missing_value", fill_zeta_);
		att_double(ncid_, varid_zeta_, "scale_factor", scale_zeta_);
		att_double(ncid_, varid_zeta_, "add_offset", off_zeta_);
	}
	return true;
#endif
}

// least-squares affine map (x, y) -> (i, j) over all nodes: the start
// guess for locate(). Exact for a regular grid in a rotated frame, and
// within a node or two for the mild distortion of a stereographic grid
// mapped to UTM over a coastal window.
void Current::build_affine() {
	double S[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
	double bi[3] = {0, 0, 0}, bj[3] = {0, 0, 0};
	for (size_t j = 0; j < ny_; j++)
		for (size_t i = 0; i < nx_; i++) {
			const size_t n = j * nx_ + i;
			const double r[3] = {1., xd_[n], yd_[n]};
			for (int p = 0; p < 3; p++) {
				for (int q = 0; q < 3; q++) S[p][q] += r[p] * r[q];
				bi[p] += r[p] * (double)i;
				bj[p] += r[p] * (double)j;
			}
		}
	// solve the 3x3 normal equations (Cramer)
	auto det3 = [](const double m[3][3]) {
		return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
			- m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
			+ m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
	};
	const double D = det3(S);
	if (!(std::fabs(D) > 0.)) {
		for (int p = 0; p < 6; p++) aff_[p] = 0.;
		return;
	}
	for (int c = 0; c < 3; c++) {
		double Mi[3][3], Mj[3][3];
		for (int p = 0; p < 3; p++)
			for (int q = 0; q < 3; q++) {
				Mi[p][q] = (q == c) ? bi[p] : S[p][q];
				Mj[p][q] = (q == c) ? bj[p] : S[p][q];
			}
		aff_[c] = det3(Mi) / D;
		aff_[3 + c] = det3(Mj) / D;
	}
}

// nearest wet node for every node (multi-source BFS over the 8-connected
// grid, i.e. nearest in grid rings), so land queries are O(1) later
void Current::build_nearest() {
	const size_t N = nx_ * ny_;
	nearest_.assign(N, -1);
	std::deque<size_t> q;
	for (size_t n = 0; n < N; n++)
		if (wet_[n]) { nearest_[n] = (int)n; q.push_back(n); }
	while (!q.empty()) {
		const size_t n = q.front();
		q.pop_front();
		const long i = (long)(n % nx_), j = (long)(n / nx_);
		for (long dj = -1; dj <= 1; dj++)
			for (long di = -1; di <= 1; di++) {
				const long ii = i + di, jj = j + dj;
				if (ii < 0 || jj < 0 || ii >= (long)nx_ || jj >= (long)ny_) continue;
				const size_t m = (size_t)(jj * (long)nx_ + ii);
				if (nearest_[m] < 0) { nearest_[m] = nearest_[n]; q.push_back(m); }
			}
	}
}

// ------------------------------------------------------------ slices

bool Current::read_slice(int n, Slice& out) const {
#if !defined(NETCDF_enable)
	(void)n; (void)out;
	return false;
#else
	const size_t NN = nx_ * ny_;
	out.index = n;
	out.t_epoch = tfile_[n];
	out.u.assign(nz_ * NN, 0.);
	out.v.assign(nz_ * NN, 0.);
	size_t start[4] = {(size_t)n, 0, 0, 0}, count[4] = {1, nz_, ny_, nx_};
	int rc = nc_get_vara_double(ncid_, varid_u_, start, count, out.u.data());
	if (rc == NC_NOERR)
		rc = nc_get_vara_double(ncid_, varid_v_, start, count, out.v.data());
	if (rc != NC_NOERR) {
		std::cerr << "[rank " << cfdwm_mpi::rank() << "] [current data] cannot read slice "
			<< n << " of " << set_.filename << ": " << nc_strerror(rc) << std::endl;
		return false;
	}
	for (size_t k = 0; k < nz_ * NN; k++) {
		double a = out.u[k], b = out.v[k];
		const bool bad = (fill_u_set_ && a == fill_u_) || (fill_v_set_ && b == fill_v_)
			|| std::isnan(a) || std::isnan(b) || std::fabs(a) > 1e30 || std::fabs(b) > 1e30;
		if (bad) { out.u[k] = NaN; out.v[k] = NaN; }
		else { out.u[k] = a * scale_u_ + off_u_; out.v[k] = b * scale_v_ + off_v_; }
	}
	if (has_zeta_) {
		out.zeta.assign(NN, 0.);
		size_t st[3] = {(size_t)n, 0, 0}, ct[3] = {1, ny_, nx_};
		rc = nc_get_vara_double(ncid_, varid_zeta_, st, ct, out.zeta.data());
		if (rc != NC_NOERR) {
			std::cerr << "[rank " << cfdwm_mpi::rank() << "] [current data] cannot read "
				<< set_.var_zeta << " slice " << n << ": " << nc_strerror(rc) << std::endl;
			return false;
		}
		for (size_t k = 0; k < NN; k++) {
			double a = out.zeta[k];
			if ((fill_zeta_set_ && a == fill_zeta_) || std::isnan(a) || std::fabs(a) > 1e30)
				out.zeta[k] = NaN;
			else
				out.zeta[k] = a * scale_zeta_ + off_zeta_;
		}
	}
	return true;
#endif
}

// the pair bracketing t_epoch; reuses already-loaded slices where possible
bool Current::load_pair(double t_epoch, std::shared_ptr<const Pair>& out) const {
	if (t_epoch < tfile_.front() - 1e-6 || t_epoch > tfile_.back() + 1e-6) {
		std::ostringstream m;
		m << "[current data] ERROR: simulation time t = " << (t_epoch - epoch0_)
			<< " s (" << fmt_epoch(t_epoch) << " UTC) is not covered by " << set_.filename << ": ";
		if (t_epoch < tfile_.front())
			m << (tfile_.front() - t_epoch) << " s before the first slice ("
				<< fmt_epoch(tfile_.front()) << ").";
		else
			m << (t_epoch - tfile_.back()) << " s after the last slice ("
				<< fmt_epoch(tfile_.back()) << "). Fetch a longer window.";
		if (cfdwm_mpi::size() > 1) std::cerr << "[rank " << cfdwm_mpi::rank() << "] ";
		std::cerr << m.str() << std::endl;
		cfdwm_mpi::abort(-1);
		return false;
	}
	int n0 = 0;
	if (nt_ > 1) {
		n0 = (int)(std::upper_bound(tfile_.begin(), tfile_.end(), t_epoch) - tfile_.begin()) - 1;
		n0 = std::max(0, std::min(n0, (int)nt_ - 2));
	}
	const int n1 = (nt_ > 1) ? n0 + 1 : 0;
	std::shared_ptr<const Pair> old = std::atomic_load(&pair_);
	std::shared_ptr<Pair> p(new Pair());
	auto take = [&](int n, Slice& dst) -> bool {
		if (old) {
			if (old->s0.index == n) { dst = old->s0; return true; }
			if (old->s1.index == n) { dst = old->s1; return true; }
		}
		return read_slice(n, dst);
	};
	if (!take(n0, p->s0)) return false;
	if (n1 == n0) p->s1 = p->s0;
	else if (!take(n1, p->s1)) return false;
	out = p;
	return true;
}

bool Current::ensure_loaded(double t) const {
	const double te = epoch0_ + t;
	std::shared_ptr<const Pair> p = std::atomic_load(&pair_);
	if (p && te >= p->s0.t_epoch - 1e-9 && te <= p->s1.t_epoch + 1e-9)
		return true;
	if (p && nt_ == 1)
		return true;
	bool ok = true;
#if defined(_OPENMP)
#pragma omp critical(cfdwm_current_load)
#endif
	{
		p = std::atomic_load(&pair_);
		if (!(p && te >= p->s0.t_epoch - 1e-9 && te <= p->s1.t_epoch + 1e-9)) {
			std::shared_ptr<const Pair> np;
			ok = load_pair(te, np);
			if (ok) std::atomic_store(&pair_, np);
		}
	}
	return ok;
}

void Current::update(double t) {
	if (!active_) return;
	ensure_loaded(t);
}

// ------------------------------------------------------------ queries

void Current::locate(double x, double y, Loc& loc) const {
	const long nxm = (long)nx_ - 1, nym = (long)ny_ - 1;
	double gi = aff_[0] + aff_[1] * x + aff_[2] * y;
	double gj = aff_[3] + aff_[4] * x + aff_[5] * y;
	if (!std::isfinite(gi)) gi = 0.;
	if (!std::isfinite(gj)) gj = 0.;
	long i = std::max(0L, std::min(nxm - 1, (long)std::floor(gi)));
	long j = std::max(0L, std::min(nym - 1, (long)std::floor(gj)));
	double a = 0.5, b = 0.5;
	const double tol = 1e-9;
	bool inside = false;
	for (int it = 0; it < 64; it++) {
		const size_t n00 = (size_t)(j * (long)nx_ + i), n10 = n00 + 1;
		const size_t n01 = n00 + nx_, n11 = n01 + 1;
		const double x00 = xd_[n00], y00 = yd_[n00];
		const double ex = xd_[n10] - x00, ey = yd_[n10] - y00;        // d/da
		const double fx = xd_[n01] - x00, fy = yd_[n01] - y00;        // d/db
		const double gx = xd_[n11] - xd_[n10] - fx, gy = yd_[n11] - yd_[n10] - fy;
		// Newton on the inverse bilinear map
		a = 0.5; b = 0.5;
		for (int k = 0; k < 12; k++) {
			const double rx = x00 + a * ex + b * fx + a * b * gx - x;
			const double ry = y00 + a * ey + b * fy + a * b * gy - y;
			const double jxa = ex + b * gx, jxb = fx + a * gx;
			const double jya = ey + b * gy, jyb = fy + a * gy;
			const double det = jxa * jyb - jxb * jya;
			if (!(std::fabs(det) > 1e-300)) break;
			const double da = (rx * jyb - jxb * ry) / det;
			const double db = (jxa * ry - rx * jya) / det;
			a -= da; b -= db;
			if (std::fabs(da) < 1e-13 && std::fabs(db) < 1e-13) break;
		}
		if (!std::isfinite(a) || !std::isfinite(b)) { a = b = 0.5; break; }
		// walk to the neighbouring quad if the point lies beyond this one
		long ni = i, nj = j;
		if (a < -tol && i > 0) ni = std::max(0L, i + (long)std::floor(a));
		else if (a > 1. + tol && i < nxm - 1) ni = std::min(nxm - 1, i + (long)std::floor(a));
		if (b < -tol && j > 0) nj = std::max(0L, j + (long)std::floor(b));
		else if (b > 1. + tol && j < nym - 1) nj = std::min(nym - 1, j + (long)std::floor(b));
		if (ni == i && nj == j) {
			inside = (a >= -tol && a <= 1. + tol && b >= -tol && b <= 1. + tol);
			break;
		}
		i = ni; j = nj;
	}
	loc.x = x; loc.y = y;
	loc.inside = inside;
	loc.i = (int)i; loc.j = (int)j;
	loc.a = std::max(0., std::min(1., a));
	loc.b = std::max(0., std::min(1., b));
	const size_t n00 = (size_t)(j * (long)nx_ + i);
	loc.corner[0] = (int)n00;
	loc.corner[1] = (int)(n00 + 1);
	loc.corner[2] = (int)(n00 + nx_ + 1);
	loc.corner[3] = (int)(n00 + nx_);
	loc.w[0] = (1. - loc.a) * (1. - loc.b);
	loc.w[1] = loc.a * (1. - loc.b);
	loc.w[2] = loc.a * loc.b;
	loc.w[3] = (1. - loc.a) * loc.b;
	int best = 0;
	for (int c = 1; c < 4; c++) if (loc.w[c] > loc.w[best]) best = c;
	loc.node = loc.corner[best];
}

bool Current::column_is_wet(const Loc& loc) const {
	if (!loc.inside) return false;
	for (int c = 0; c < 4; c++)
		if (wet_[loc.corner[c]]) return true;
	return false;
}

bool Current::interp_level(const double* f, const Loc& loc, bool column_wet,
	int fill, double& out) const {
	// wet corners of the quad: renormalised bilinear
	if (loc.inside) {
		double sw = 0., sv = 0.;
		int nv = 0;
		double plain = 0.;
		for (int c = 0; c < 4; c++) {
			const double v = f[loc.corner[c]];
			if (!valid(v)) continue;
			sw += loc.w[c]; sv += loc.w[c] * v; plain += v; nv++;
		}
		if (nv > 0) {
			out = (sw > 1e-12) ? sv / sw : plain / nv;
			return true;
		}
		if (column_wet) return false;         // below the bottom here
	}
	// dry column (land) or outside the footprint
	if (fill == 0) { out = 0.; return true; }
	const int nn = nearest_[loc.node];
	if (nn < 0) return false;
	if (fill == 1) {
		if (!valid(f[nn])) return false;
		out = f[nn];
		return true;
	}
	// extrapolate: least-squares plane through the (up to) three nearest wet
	// nodes with a value at this level, searched in rings around the node
	const long ci = (long)(loc.node % nx_), cj = (long)(loc.node / nx_);
	struct Cand { double d2; int n; };
	std::vector<Cand> cand;
	const double x = loc.x, y = loc.y;
	for (int R = 1; R <= 4 && cand.size() < 3; R++) {
		cand.clear();
		for (long dj = -R; dj <= R; dj++)
			for (long di = -R; di <= R; di++) {
				const long ii = ci + di, jj = cj + dj;
				if (ii < 0 || jj < 0 || ii >= (long)nx_ || jj >= (long)ny_) continue;
				const int n = (int)(jj * (long)nx_ + ii);
				if (!wet_[n] || !valid(f[n])) continue;
				const double ddx = xd_[n] - x, ddy = yd_[n] - y;
				cand.push_back({ddx * ddx + ddy * ddy, n});
			}
	}
	if (cand.empty()) {
		if (!valid(f[nn])) return false;
		out = f[nn];
		return true;
	}
	std::sort(cand.begin(), cand.end(), [](const Cand& p, const Cand& q) { return p.d2 < q.d2; });
	if (cand.size() == 1) { out = f[cand[0].n]; return true; }
	if (cand.size() >= 3) {
		// plane v = c0 + c1 (x - x0) + c2 (y - y0) through the three nearest
		const int n0 = cand[0].n, n1 = cand[1].n, n2 = cand[2].n;
		const double ax = xd_[n1] - xd_[n0], ay = yd_[n1] - yd_[n0];
		const double bx = xd_[n2] - xd_[n0], by = yd_[n2] - yd_[n0];
		const double det = ax * by - ay * bx;
		const double scale = (ax * ax + ay * ay) * (bx * bx + by * by);
		if (std::fabs(det) > 1e-6 * std::sqrt(std::max(scale, 1e-300))) {
			const double dv1 = f[n1] - f[n0], dv2 = f[n2] - f[n0];
			const double c1 = (dv1 * by - dv2 * ay) / det;
			const double c2 = (ax * dv2 - bx * dv1) / det;
			out = f[n0] + c1 * (x - xd_[n0]) + c2 * (y - yd_[n0]);
			return true;
		}
	}
	// two usable nodes (or three collinear): linear along their segment
	const int n0 = cand[0].n, n1 = cand[1].n;
	const double ex = xd_[n1] - xd_[n0], ey = yd_[n1] - yd_[n0];
	const double L2 = ex * ex + ey * ey;
	const double s = (L2 > 0.) ? ((x - xd_[n0]) * ex + (y - yd_[n0]) * ey) / L2 : 0.;
	out = f[n0] + s * (f[n1] - f[n0]);
	return true;
}

bool Current::profile_uv(const Slice& s, const Loc& loc, bool column_wet,
	double d, double& u, double& v) const {
	const size_t NN = nx_ * ny_;
	// valid levels at this location
	double zu[64], zv[64], zd[64];
	std::vector<double> bu, bv, bd;
	double *pu = zu, *pv = zv, *pd = zd;
	if (nz_ > 64) {
		bu.resize(nz_); bv.resize(nz_); bd.resize(nz_);
		pu = bu.data(); pv = bv.data(); pd = bd.data();
	}
	int nv = 0;
	for (size_t k = 0; k < nz_; k++) {
		double uk, vk;
		if (!interp_level(&s.u[k * NN], loc, column_wet, set_.horizontal_fill, uk)) continue;
		if (!interp_level(&s.v[k * NN], loc, column_wet, set_.horizontal_fill, vk)) continue;
		pu[nv] = uk; pv[nv] = vk; pd[nv] = depth_[k]; nv++;
	}
	if (nv == 0) return false;
	if (d <= pd[0]) {
		if (set_.vertical_fill == 0 && d < pd[0] - 1e-12) { u = v = 0.; return true; }
		u = pu[0]; v = pv[0];
		return true;
	}
	if (d >= pd[nv - 1]) {
		if (set_.vertical_fill == 0 && d > pd[nv - 1] + 1e-12) { u = v = 0.; return true; }
		u = pu[nv - 1]; v = pv[nv - 1];
		return true;
	}
	int k = 0;
	while (k < nv - 2 && d > pd[k + 1]) k++;
	const double w = (d - pd[k]) / (pd[k + 1] - pd[k]);
	u = pu[k] * (1. - w) + pu[k + 1] * w;
	v = pv[k] * (1. - w) + pv[k + 1] * w;
	return true;
}

double Current::h_source_at(const Loc& loc, bool column_wet) const {
	double h;
	if (!has_h_) return NaN;
	if (!interp_level(h_.data(), loc, column_wet, 1, h)) return NaN;
	return h;
}

double Current::convergence_at(const Loc& loc) const {
	// lon/lat are complete, so a plain bilinear over the quad corners
	// (clamped weights outside the footprint)
	double g = 0.;
	for (int c = 0; c < 4; c++) g += loc.w[c] * gam_[loc.corner[c]];
	return g;
}

double Current::ramp_factor(double t) const {
	return ramp_fn_ ? ramp_fn_(t) : 1.;
}

bool Current::time_coverage(double& t_first, double& t_last) const {
	t_first = t_last = 0.;
	if (!active_ || tfile_.empty()) return false;
	t_first = tfile_.front() - epoch0_;
	t_last = tfile_.back() - epoch0_;
	return true;
}

// unramped surface mean along the flagged sides of the footprint box
bool Current::mean_boundary(double t, const int sides[4], double& U, double& V) const {
	U = V = 0.;
	if (!active_) return false;
	int use[4] = {sides[0], sides[1], sides[2], sides[3]};
	if (!use[0] && !use[1] && !use[2] && !use[3]) use[0] = use[1] = use[2] = use[3] = 1;
	const int ns = 50;
	double su = 0., sv = 0.;
	long cnt = 0;
	auto sample = [&](double x, double y) {
		Loc loc;
		locate(x, y, loc);
		if (!column_is_wet(loc)) return;
		double u, v;
		uv_impl(x, y, 0., t, false, u, v);
		su += u; sv += v; cnt++;
	};
	// the sample lines sit a little inside the box: on the box edge itself
	// (the file footprint when no lsgrid bounds are given) a point can fall
	// outside the node set and count as dry
	const double ix = 0.005 * (mean_box_[1] - mean_box_[0]);
	const double iy = 0.005 * (mean_box_[3] - mean_box_[2]);
	const double x0 = mean_box_[0] + ix, x1 = mean_box_[1] - ix;
	const double y0 = mean_box_[2] + iy, y1 = mean_box_[3] - iy;
	for (int ii = 0; ii < ns; ii++) {
		const double fx = (ii + 0.5) / ns;
		if (use[2]) sample(x0 + (x1 - x0) * fx, y0);   // bottom
		if (use[3]) sample(x0 + (x1 - x0) * fx, y1);   // top
		if (use[0]) sample(x0, y0 + (y1 - y0) * fx);   // left
		if (use[1]) sample(x1, y0 + (y1 - y0) * fx);   // right
	}
	if (cnt == 0) {
		cfdwm_mpi::err() << "[current data] boundary mean: no wet sample on the "
			"selected sides of the footprint box (" << mean_box_[0] << ".." << mean_box_[1]
			<< ", " << mean_box_[2] << ".." << mean_box_[3] << ")." << std::endl;
		return false;
	}
	U = su / cnt; V = sv / cnt;
	return true;
}

void Current::uv(double x, double y, double z, double t, double& u, double& v) const {
	uv_impl(x, y, z, t, true, u, v);
}

void Current::uv_impl(double x, double y, double z, double t, bool ramped,
	double& u, double& v) const {
	u = v = 0.;
	if (!active_) return;
	const double r = ramped ? ramp_factor(t) : 1.;
	if (r == 0.) return;   // before the current ramp start: exactly zero, no lookup
	std::shared_ptr<const Pair> p = std::atomic_load(&pair_);
	const double te = epoch0_ + t;
	if (!p || ((te < p->s0.t_epoch - 1e-9 || te > p->s1.t_epoch + 1e-9) && nt_ > 1)) {
		ensure_loaded(t);
		p = std::atomic_load(&pair_);
		if (!p) return;
	}
	Loc loc;
	locate(x, y, loc);
	const bool cw = column_is_wet(loc);
	const double d = -z;
	double u0, v0, u1 = 0., v1 = 0.;
	if (!profile_uv(p->s0, loc, cw, d, u0, v0)) return;
	double w = 0.;
	if (p->s1.index != p->s0.index) {
		if (!profile_uv(p->s1, loc, cw, d, u1, v1)) return;
		const double dt = p->s1.t_epoch - p->s0.t_epoch;
		w = (dt > 0.) ? std::max(0., std::min(1., (te - p->s0.t_epoch) / dt)) : 0.;
	}
	double ue = u0 * (1. - w) + u1 * w;
	double vn = v0 * (1. - w) + v1 * w;
	if (set_.preserve == 1) {
		const double hs = h_source_at(loc, cw);
		const double hl = h_local_ ? h_local_(x, y) : NaN;
		if (!valid(hs) || !valid(hl) || !(hl > 0.)) { u = v = 0.; return; }
		const double fac = hs / hl;
		ue *= fac; vn *= fac;
	}
	// true east/north -> UTM grid east/north (meridian convergence), then
	// -> domain frame (user rotation)
	const double g = convergence_at(loc);
	const double cg = std::cos(g), sg = std::sin(g);
	const double ug = ue * cg - vn * sg;
	const double vg = ue * sg + vn * cg;
	u = r * (ug * cosr_ + vg * sinr_);
	v = r * (-ug * sinr_ + vg * cosr_);
}

double Current::elev(double x, double y, double t) const {
	if (!active_ || !set_.use_level) return 0.;
	if (!has_zeta_) return set_.level_shift;
	std::shared_ptr<const Pair> p = std::atomic_load(&pair_);
	const double te = epoch0_ + t;
	if (!p || ((te < p->s0.t_epoch - 1e-9 || te > p->s1.t_epoch + 1e-9) && nt_ > 1)) {
		ensure_loaded(t);
		p = std::atomic_load(&pair_);
		if (!p) return set_.level_shift;
	}
	Loc loc;
	locate(x, y, loc);
	const bool cw = column_is_wet(loc);
	double z0, z1 = 0.;
	// the level always fills with 'nearest'
	if (!interp_level(p->s0.zeta.data(), loc, cw, 1, z0)) return set_.level_shift;
	double w = 0.;
	if (p->s1.index != p->s0.index) {
		if (!interp_level(p->s1.zeta.data(), loc, cw, 1, z1)) return set_.level_shift;
		const double dt = p->s1.t_epoch - p->s0.t_epoch;
		w = (dt > 0.) ? std::max(0., std::min(1., (te - p->s0.t_epoch) / dt)) : 0.;
	}
	return z0 * (1. - w) + z1 * w + set_.level_shift;
}

// surface mean over the footprint box (lsgrid bounds, else the file
// footprint), counting only sample points whose column is in water
bool Current::mean_impl(double t, bool ramped, double& U, double& V) const {
	U = V = 0.;
	if (!active_) return false;
	const int ns = 25;
	double su = 0., sv = 0.;
	long cnt = 0;
	for (int jj = 0; jj < ns; jj++)
		for (int ii = 0; ii < ns; ii++) {
			const double x = mean_box_[0] + (mean_box_[1] - mean_box_[0]) * (ii + 0.5) / ns;
			const double y = mean_box_[2] + (mean_box_[3] - mean_box_[2]) * (jj + 0.5) / ns;
			Loc loc;
			locate(x, y, loc);
			if (!column_is_wet(loc)) continue;
			double u, v;
			uv_impl(x, y, 0., t, ramped, u, v);
			su += u; sv += v; cnt++;
		}
	if (cnt > 0) { U = su / cnt; V = sv / cnt; }
	return true;
}

bool Current::mean(double t, double& U, double& V) const {
	return mean_impl(t, true, U, V);
}

bool Current::mean_unramped(double t, double& U, double& V) const {
	return mean_impl(t, false, U, V);
}

// ------------------------------------------------------------ report

void Current::report() const {
	const bool footprint_given = mean_box_given_;
	std::ostream& o = cfdwm_mpi::out();
	o << "-------------------------------------" << std::endl;
	o << "Current data (netCDF): startup report" << std::endl;
	o << "-------------------------------------" << std::endl;
	o << "file: " << set_.filename << std::endl;
	o << "grid: " << nx_ << " x " << ny_ << " nodes, " << nz_ << " depth levels ("
		<< depth_.front() << " .. " << depth_.back() << " m), " << nt_ << " time slices" << std::endl;
	o << "grid mapping found: " << mapping_report_ << " ; coordinates taken from lon/lat "
		"-> UTM zone " << set_.utm_zone << ", shift (" << set_.x_shift << ", " << set_.y_shift
		<< "), rotation " << set_.rotation << " deg" << std::endl;
	o << "file footprint in the domain frame: x in [" << fxmin_ << ", " << fxmax_
		<< "], y in [" << fymin_ << ", " << fymax_ << "] m" << std::endl;
	{
		Loc lc;
		locate(0.5 * (mean_box_[0] + mean_box_[1]), 0.5 * (mean_box_[2] + mean_box_[3]), lc);
		o << "meridian convergence at the footprint centre: "
			<< convergence_at(lc) * 180. / PI_ << " deg (true north -> UTM grid north; "
			"u/v are rotated by it before the 'rotation' keyword is applied)" << std::endl;
	}
	o << "time coverage: " << fmt_epoch(tfile_.front()) << " .. " << fmt_epoch(tfile_.back())
		<< " UTC";
	if (nt_ > 1)
		o << " (slice spacing " << (tfile_[1] - tfile_[0]) << " s)";
	o << "; simulation t = 0 at " << fmt_epoch(epoch0_) << " UTC = "
		<< (epoch0_ - tfile_.front()) << " s into the file, "
		<< (tfile_.back() - epoch0_) << " s of run time covered" << std::endl;
	o << "level: " << (set_.use_level ? (has_zeta_ ? "zeta" : "no zeta variable") : "ignored (use_level 0)")
		<< ", level_shift " << set_.level_shift << " m; velocity ramp: "
		<< (ramp_fn_ ? "the [ramps] current ramp" : "none") << " (the level is never ramped); horizontal_fill "
		<< (set_.horizontal_fill == 0 ? "zero" : set_.horizontal_fill == 1 ? "nearest" : "extrapolate")
		<< ", vertical_fill " << (set_.vertical_fill == 0 ? "zero" : "nearest")
		<< ", preserve " << (set_.preserve == 1 ? "transport" : "velocity")
		<< ", dispersion " << (set_.dispersion == 1 ? "mean (irregular components Doppler shifted with the boundary-mean current)" : "none")
		<< std::endl;
	double U, V;
	mean_unramped(0., U, V);
	// mean level over the same box
	const int ns = 25;
	double sz = 0.;
	long cz = 0;
	for (int jj = 0; jj < ns; jj++)
		for (int ii = 0; ii < ns; ii++) {
			const double x = mean_box_[0] + (mean_box_[1] - mean_box_[0]) * (ii + 0.5) / ns;
			const double y = mean_box_[2] + (mean_box_[3] - mean_box_[2]) * (jj + 0.5) / ns;
			Loc loc;
			locate(x, y, loc);
			if (!column_is_wet(loc)) continue;
			sz += elev(x, y, 0.);
			cz++;
		}
	o << "footprint for the mean: x in [" << mean_box_[0] << ", " << mean_box_[1]
		<< "], y in [" << mean_box_[2] << ", " << mean_box_[3] << "] m ("
		<< (footprint_given ? "lsgrid bounds" : "file footprint") << ")" << std::endl;
	o << "mean surface current at t = 0 (domain frame, before the ramp): U = " << U
		<< " m/s, V = " << V << " m/s, |U| = " << std::sqrt(U * U + V * V)
		<< " m/s, direction " << std::atan2(V, U) * 180. / PI_ << " deg from the x-axis"
		<< std::endl;
	o << "mean level at t = 0: " << (cz > 0 ? sz / cz : 0.) << " m ("
		<< cz << " of " << ns * ns << " sample points in water)" << std::endl;
	int on_land = 0;
	const double cx[4] = {mean_box_[0], mean_box_[1], mean_box_[1], mean_box_[0]};
	const double cy[4] = {mean_box_[2], mean_box_[2], mean_box_[3], mean_box_[3]};
	for (int c = 0; c < 4; c++) {
		Loc loc;
		locate(cx[c], cy[c], loc);
		if (!column_is_wet(loc)) on_land++;
	}
	o << "footprint corners on land / outside the file: " << on_land << " of 4" << std::endl;
	if (on_land > 0)
		o << "NOTE: land corners are served by horizontal_fill; check that the domain "
			"boundary really lies in water in the source model." << std::endl;
	if (set_.utm_zone > 0 && std::fabs(fxmax_ - fxmin_) > 2.0e6)
		o << "WARNING: the file footprint spans more than 2000 km; check utm_zone." << std::endl;
}
