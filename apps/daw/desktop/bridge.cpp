#include "bridge.hpp"

#include "engine_id.hpp"  // made by engine_id.cmake

#include "instruments.hpp"
#include "studio.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace bridge {

// =====================================================================================================
// JSON
// =====================================================================================================
namespace {

class Parser {
public:
	explicit Parser(const std::string& s) : s(s) {}
	Value document() {
		Value v = value();
		space();
		if (i != s.size()) fail("unexpected text after the value");
		return v;
	}

private:
	[[noreturn]] void fail(const char* what) const {
		throw std::runtime_error(std::string("bridge: malformed JSON (") + what + ") at " + std::to_string(i));
	}
	void space() { while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) ++i; }
	bool take(char c) { space(); if (i < s.size() && s[i] == c) { ++i; return true; } return false; }
	void expect(char c) { if (!take(c)) fail("expected punctuation"); }
	bool word(const char* w) {
		const std::size_t n = std::strlen(w);
		if (s.compare(i, n, w) == 0) { i += n; return true; }
		return false;
	}

	Value value() {
		space();
		if (i >= s.size()) fail("unexpected end");
		Value v;
		const char c = s[i];
		if (c == '[') {
			++i;
			v.kind = Value::Kind::Array;
			if (take(']')) return v;
			do v.items.push_back(value()); while (take(','));
			expect(']');
		} else if (c == '{') {
			++i;
			v.kind = Value::Kind::Object;
			if (take('}')) return v;
			do {
				space();
				if (i >= s.size() || s[i] != '"') fail("expected a key");
				std::string k = string();
				expect(':');
				v.fields[k] = value();
			} while (take(','));
			expect('}');
		} else if (c == '"') {
			v.kind = Value::Kind::String;
			v.text = string();
		} else if (word("true")) {
			v.kind = Value::Kind::Bool; v.number = 1.0;
		} else if (word("false")) {
			v.kind = Value::Kind::Bool;
		} else if (word("null")) {
			v.kind = Value::Kind::Null;
		} else {
			const char* start = s.c_str() + i;
			char* end = nullptr;
			v.number = std::strtod(start, &end);
			if (end == start) fail("expected a value");
			i += std::size_t(end - start);
			v.kind = Value::Kind::Number;
		}
		return v;
	}

	static void utf8(std::string& out, unsigned cp) {
		if (cp < 0x80) out += char(cp);
		else if (cp < 0x800) { out += char(0xC0 | (cp >> 6)); out += char(0x80 | (cp & 0x3F)); }
		else if (cp < 0x10000) { out += char(0xE0 | (cp >> 12)); out += char(0x80 | ((cp >> 6) & 0x3F)); out += char(0x80 | (cp & 0x3F)); }
		else { out += char(0xF0 | (cp >> 18)); out += char(0x80 | ((cp >> 12) & 0x3F)); out += char(0x80 | ((cp >> 6) & 0x3F)); out += char(0x80 | (cp & 0x3F)); }
	}
	unsigned hex4() {
		if (i + 4 > s.size()) fail("short \\u escape");
		unsigned v = 0;
		for (int k = 0; k < 4; ++k) {
			const char c = s[i++];
			v <<= 4;
			if (c >= '0' && c <= '9') v |= unsigned(c - '0');
			else if (c >= 'a' && c <= 'f') v |= unsigned(c - 'a' + 10);
			else if (c >= 'A' && c <= 'F') v |= unsigned(c - 'A' + 10);
			else fail("bad \\u escape");
		}
		return v;
	}
	std::string string() {
		++i;  // opening quote
		std::string out;
		while (true) {
			if (i >= s.size()) fail("unterminated string");
			const char c = s[i++];
			if (c == '"') break;
			if (c != '\\') { out += c; continue; }
			if (i >= s.size()) fail("unterminated escape");
			const char e = s[i++];
			switch (e) {
			case '"': out += '"'; break;
			case '\\': out += '\\'; break;
			case '/': out += '/'; break;
			case 'b': out += '\b'; break;
			case 'f': out += '\f'; break;
			case 'n': out += '\n'; break;
			case 'r': out += '\r'; break;
			case 't': out += '\t'; break;
			case 'u': {
				unsigned cp = hex4();
				if (cp >= 0xD800 && cp < 0xDC00 && i + 6 <= s.size() && s[i] == '\\' && s[i + 1] == 'u') {
					i += 2;
					const unsigned lo = hex4();
					cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
				}
				utf8(out, cp);
				break;
			}
			default: fail("bad escape");
			}
		}
		return out;
	}

	const std::string& s;
	std::size_t i = 0;
};

} // namespace

Value parse(const std::string& json) { return Parser(json).document(); }

const Value& Value::at(std::size_t k) const {
	if (kind != Kind::Array || k >= items.size()) throw std::runtime_error("bridge: missing argument " + std::to_string(k));
	return items[k];
}
double Value::num(std::size_t k) const {
	const Value& v = at(k);
	if (v.kind != Kind::Number && v.kind != Kind::Bool) throw std::runtime_error("bridge: argument " + std::to_string(k) + " is not a number");
	return v.number;
}
std::vector<double> Value::numbers() const {
	std::vector<double> out;
	if (kind != Kind::Array) return out;
	for (std::size_t k = 0; k < items.size(); ++k) out.push_back(num(k));
	return out;
}

std::string quote(const std::string& s) {
	std::string o = "\"";
	for (unsigned char c : s) {
		switch (c) {
		case '"': o += "\\\""; break;
		case '\\': o += "\\\\"; break;
		case '\n': o += "\\n"; break;
		case '\r': o += "\\r"; break;
		case '\t': o += "\\t"; break;
		default:
			if (c < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; }
			else o += char(c);
		}
	}
	return o + "\"";
}

// =====================================================================================================
// Base64
// =====================================================================================================
namespace { const char* B64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"; }

std::string base64(const void* data, std::size_t n) {
	const auto* p = static_cast<const unsigned char*>(data);
	std::string o;
	o.reserve((n + 2) / 3 * 4);
	std::size_t k = 0;
	for (; k + 3 <= n; k += 3) {
		const unsigned v = (unsigned(p[k]) << 16) | (unsigned(p[k + 1]) << 8) | p[k + 2];
		o += B64[(v >> 18) & 63]; o += B64[(v >> 12) & 63]; o += B64[(v >> 6) & 63]; o += B64[v & 63];
	}
	if (n - k == 1) {
		const unsigned v = unsigned(p[k]) << 16;
		o += B64[(v >> 18) & 63]; o += B64[(v >> 12) & 63]; o += "==";
	} else if (n - k == 2) {
		const unsigned v = (unsigned(p[k]) << 16) | (unsigned(p[k + 1]) << 8);
		o += B64[(v >> 18) & 63]; o += B64[(v >> 12) & 63]; o += B64[(v >> 6) & 63]; o += '=';
	}
	return o;
}

std::vector<unsigned char> unbase64(const std::string& s) {
	std::vector<unsigned char> out;
	unsigned v = 0;
	int bits = 0;
	for (char c : s) {
		const char* f = std::strchr(B64, c);
		if (c == '=' || !f || !c) break;
		v = (v << 6) | unsigned(f - B64);
		bits += 6;
		if (bits >= 8) { bits -= 8; out.push_back((unsigned char)((v >> bits) & 0xFF)); }
	}
	return out;
}

namespace {
// 32-bit floats, little-endian (every platform the studio runs on is little-endian)
std::string floats(const std::vector<float>& x) { return base64(x.data(), x.size() * sizeof(float)); }
}

// =====================================================================================================
// The calls
// =====================================================================================================
std::string catalogue(const std::string&) { return daw::catalogue_json(); }

// ---- Saved notes (see bridge.hpp)
namespace {
namespace fs = std::filesystem;
const char MAGIC[8] = { 'a', 'u', 'd', 'P', 'h', 'y', 's', '1' };
fs::path kept_dir;                    // this build's folder; empty: notes are not kept
std::uintmax_t kept_max = 0;
std::atomic<unsigned> kept_count{ 0 };
std::mutex trim_m;

std::uint64_t fnv1a(const char* p, std::size_t n, std::uint64_t h = 14695981039346656037ull) {
	for (std::size_t k = 0; k < n; ++k) h = (h ^ static_cast<unsigned char>(p[k])) * 1099511628211ull;
	return h;
}
std::string hex(std::uint64_t h) {
	char b[17];
	std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(h));
	return b;
}
// Everything the note depends on, as numbers, each list preceded by its length
std::vector<double> note_key(int inst, int note, double vel, double hold, const double* params, const daw::Expression& e) {
	std::vector<double> k{ double(inst), double(note), vel, hold };
	k.insert(k.end(), params, params + daw::MAX_PARAMS);
	for (const auto* line : { &e.pitch, &e.dynamics }) {
		k.push_back(double(line->size()));
		for (const auto& [t, v] : *line) { k.push_back(t); k.push_back(v); }
	}
	return k;
}
fs::path note_file(const std::vector<double>& key) {
	return kept_dir / (hex(fnv1a(reinterpret_cast<const char*>(key.data()), key.size() * sizeof(double))) + ".note");
}
// A file: MAGIC, key length, frames (64-bit), the key, left, right
bool read_note(const std::vector<double>& key, daw::Stereo& s) {
	const auto file = note_file(key);
	std::error_code ec;
	const auto size = fs::file_size(file, ec);
	if (ec) return false;
	std::ifstream in(file, std::ios::binary);
	char magic[8];
	std::uint64_t n[2];
	if (!in.read(magic, 8) || !in.read(reinterpret_cast<char*>(n), 16)) return false;
	const std::uintmax_t head = 24 + key.size() * sizeof(double);
	if (std::memcmp(magic, MAGIC, 8) != 0 || n[0] != key.size() || n[1] > size || size != head + 2 * sizeof(float) * n[1]) return false;
	std::vector<double> k(key.size());
	if (!in.read(reinterpret_cast<char*>(k.data()), std::streamsize(k.size() * sizeof(double)))) return false;
	if (std::memcmp(k.data(), key.data(), k.size() * sizeof(double)) != 0) return false;
	s.left.resize(std::size_t(n[1]));
	s.right.resize(std::size_t(n[1]));
	for (auto* x : { &s.left, &s.right })
		if (!in.read(reinterpret_cast<char*>(x->data()), std::streamsize(x->size() * sizeof(float)))) return false;
	fs::last_write_time(file, fs::file_time_type::clock::now(), ec);  // when it was last used
	return true;
}
void trim_notes() {
	std::lock_guard<std::mutex> g(trim_m);
	struct Kept { fs::file_time_type used; std::uintmax_t bytes; fs::path file; };
	std::vector<Kept> all;
	std::uintmax_t total = 0;
	std::error_code ec, one;
	for (fs::directory_iterator i(kept_dir, ec), end; !ec && i != end; i.increment(ec)) {
		if (i->path().extension() != ".note") continue;
		const auto bytes = i->file_size(one);
		if (one) continue;
		const auto used = i->last_write_time(one);
		if (one) continue;
		all.push_back({ used, bytes, i->path() });
		total += bytes;
	}
	if (total <= kept_max) return;
	std::sort(all.begin(), all.end(), [](const Kept& a, const Kept& b) { return a.used < b.used; });
	for (const auto& k : all) {
		if (total <= kept_max / 10 * 9) break;
		if (fs::remove(k.file, one)) total -= k.bytes;
	}
}
void write_note(const std::vector<double>& key, const daw::Stereo& s) {
	const auto file = note_file(key);
	const unsigned count = ++kept_count;
	auto tmp = file;
	tmp += "." + std::to_string(count) + ".tmp";  // written beside it, then renamed: never half a note
	std::error_code ec;
	{
		std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
		const std::uint64_t n[2] = { key.size(), s.left.size() };
		out.write(MAGIC, 8);
		out.write(reinterpret_cast<const char*>(n), 16);
		out.write(reinterpret_cast<const char*>(key.data()), std::streamsize(key.size() * sizeof(double)));
		for (const auto* x : { &s.left, &s.right }) out.write(reinterpret_cast<const char*>(x->data()), std::streamsize(x->size() * sizeof(float)));
		out.close();
		if (!out) { fs::remove(tmp, ec); return; }
	}
	fs::rename(tmp, file, ec);
	if (ec) fs::remove(tmp, ec);
	if (count % 64 == 0) trim_notes();
}
} // namespace

std::string engine_id() { return std::string("desktop-") + AUDPHYS_ENGINE_ID; }

void keep_renders(const std::string& engine, std::uintmax_t max_bytes) {
	kept_dir.clear();
	const auto root = render_dir();
	const std::string build = hex(fnv1a(engine.data(), engine.size()));
	std::error_code ec, one;
	fs::create_directories(root / build, ec);
	if (ec) return;
	std::vector<fs::path> old;
	for (fs::directory_iterator i(root, ec), end; !ec && i != end; i.increment(ec)) {
		// only folders named as this function names them
		const std::string name = utf8_of(i->path().filename());
		if (i->is_directory(one) && name != build && name.size() == 16 && name.find_first_not_of("0123456789abcdef") == std::string::npos) old.push_back(i->path());
	}
	for (const auto& p : old) fs::remove_all(p, one);
	kept_max = max_bytes;
	kept_dir = root / build;
	trim_notes();
}

std::string render(const std::string& req) {
	const Value a = parse(req);
	const int inst = int(a.num(0)), note = int(a.num(1));
	const double vel = a.num(2), hold = a.num(3);
	if (inst < 0 || std::size_t(inst) >= daw::catalogue().size()) throw std::runtime_error("bridge: no such instrument");
	double params[daw::MAX_PARAMS] = {};
	const std::vector<double> p = a.at(4).numbers();
	for (std::size_t k = 0; k < p.size() && k < std::size_t(daw::MAX_PARAMS); ++k) params[k] = p[k];
	// the note's lines, as the page sends them to the browser engine: [n, t, v, ..., m, t, v, ...]
	daw::Expression e;
	if (a.items.size() > 5) {
		const std::vector<double> c = a.at(5).numbers();
		std::size_t k = 0;
		auto take = [&](std::vector<std::pair<double, double>>& line) {
			if (k >= c.size()) return;
			const std::size_t n = std::size_t(std::max(0.0, c[k++]));
			for (std::size_t j = 0; j < n && k + 1 < c.size(); ++j, k += 2) line.push_back({ c[k], c[k + 1] });
		};
		take(e.pitch);
		take(e.dynamics);
	}
	const auto t0 = std::chrono::steady_clock::now();
	const bool once = a.items.size() > 6 && a.at(6).kind == Value::Kind::Bool && a.at(6).number != 0.0;
	daw::Stereo s;
	if (kept_dir.empty()) s = daw::render(inst, note, vel, hold, params, &e);
	else if (const auto key = note_key(inst, note, vel, hold, params, e); !read_note(key, s)) {
		s = daw::render(inst, note, vel, hold, params, &e);
		if (!once) write_note(key, s);
	}
	const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	return "{\"L\":\"" + floats(s.left) + "\",\"R\":\"" + floats(s.right) + "\",\"ms\":" + std::to_string(ms) + "}";
}

std::string room(const std::string& req) {
	// [lx, ly, lz, walls (36 numbers: 6 surfaces x 6 octaves), sx, sy, sz, mx, my, mz, facing, kind, seed, instrument, yaw]
	const Value a = parse(req);
	daw::RoomRequest q{ a.num(0), a.num(1), a.num(2), {}, a.num(4), a.num(5), a.num(6), a.num(7), a.num(8), a.num(9),
	                    a.num(10), int(a.num(11)), unsigned(a.num(12)), int(a.num(13)), a.num(14) };
	const std::vector<double> w = a.at(3).numbers();
	if (w.size() != std::size_t(daw::SURFACES * daw::OCTAVES)) throw std::runtime_error("bridge: walls need 36 numbers");
	for (int s = 0; s < daw::SURFACES; ++s)
		for (int o = 0; o < daw::OCTAVES; ++o) q.walls[std::size_t(s)][std::size_t(o)] = w[std::size_t(s * daw::OCTAVES + o)];
	if (q.instrument < 0 || std::size_t(q.instrument) >= daw::catalogue().size()) throw std::runtime_error("bridge: no such instrument");
	const daw::RoomResponse r = daw::room_response(q);
	return "{\"L\":\"" + floats(r.left) + "\",\"R\":\"" + floats(r.right) + "\",\"t60\":" + std::to_string(r.t60) + "}";
}

std::string pattern(const std::string& req) {
	const Value a = parse(req);
	const int inst = int(a.num(0));
	if (inst < 0 || std::size_t(inst) >= daw::catalogue().size()) throw std::runtime_error("bridge: no such instrument");
	std::ostringstream o;
	o.precision(9);
	o << "{\"data\":[";
	for (int band = 0; band < 4; ++band) {
		const auto g = daw::radiation_pattern(inst, band, a.num(1), 72);
		for (std::size_t k = 0; k < g.size(); ++k) o << (band || k ? "," : "") << g[k];
	}
	o << "],\"summary\":" << quote(daw::radiation(inst).summary) << "}";
	return o.str();
}

// ---- Storage: one file per key in the data folder
namespace {
std::mutex store_m;
std::filesystem::path override_dir;

bool good_key(const std::string& k) {
	if (k.empty() || k.size() > 80) return false;
	for (char c : k)
		if (!((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '-' || c == '_' || c == '.')) return false;
	return k.find("..") == std::string::npos;
}
} // namespace

void set_data_dir(const std::filesystem::path& p) { override_dir = p; }

std::filesystem::path data_dir() {
	if (!override_dir.empty()) return override_dir;
#ifdef _WIN32
	if (const wchar_t* a = _wgetenv(L"APPDATA")) return std::filesystem::path(a) / L"audPhys Studio";
	return std::filesystem::current_path() / "audPhys Studio";
#else
	if (const char* x = std::getenv("XDG_CONFIG_HOME"); x && *x) return std::filesystem::path(x) / "audphys-studio";
	if (const char* h = std::getenv("HOME")) return std::filesystem::path(h) / ".config" / "audphys-studio";
	return std::filesystem::current_path() / "audphys-studio";
#endif
}

std::filesystem::path render_dir() {
	if (!override_dir.empty()) return override_dir / "renders";
#ifdef _WIN32
	if (const wchar_t* a = _wgetenv(L"LOCALAPPDATA")) return std::filesystem::path(a) / L"audPhys Studio" / L"renders";
#else
	if (const char* x = std::getenv("XDG_CACHE_HOME"); x && *x) return std::filesystem::path(x) / "audphys-studio" / "renders";
	if (const char* h = std::getenv("HOME")) return std::filesystem::path(h) / ".cache" / "audphys-studio" / "renders";
#endif
	return data_dir() / "renders";
}

std::string store_load(const std::string&) {
	std::lock_guard<std::mutex> g(store_m);
	std::string o = "{";
	std::error_code ec;
	const auto dir = data_dir();
	bool first = true;
	for (const auto& entry : std::filesystem::directory_iterator(dir, ec)) {
		if (!entry.is_regular_file() || entry.path().extension() != ".json") continue;
		const std::string key = entry.path().stem().string();
		if (!good_key(key)) continue;
		std::ifstream in(entry.path(), std::ios::binary);
		std::stringstream text;
		text << in.rdbuf();
		o += (first ? "" : ",") + quote(key) + ":" + quote(text.str());
		first = false;
	}
	return o + "}";
}

std::string store_save(const std::string& req) {
	const Value a = parse(req);
	const Value& key = a.at(0);
	if (key.kind != Value::Kind::String || !good_key(key.text)) throw std::runtime_error("bridge: bad storage key");
	std::lock_guard<std::mutex> g(store_m);
	const auto dir = data_dir();
	std::filesystem::create_directories(dir);
	const auto file = dir / (key.text + ".json");
	const Value& text = a.at(1);
	if (text.kind == Value::Kind::Null || (text.kind == Value::Kind::String && text.text.empty())) {
		std::error_code ec;
		std::filesystem::remove(file, ec);
		return "true";
	}
	if (text.kind != Value::Kind::String) throw std::runtime_error("bridge: storage text must be a string");
	// write beside it, then replace: a crash mid-write never leaves half a song
	const auto tmp = dir / (key.text + ".json.tmp");
	{
		std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
		out << text.text;
		if (!out) throw std::runtime_error("bridge: could not write " + tmp.string());
	}
	std::filesystem::rename(tmp, file);
	return "true";
}

// =====================================================================================================
// Files the page chose with a dialog: projects (text) and exports (WAV, MIDI; sent in pieces of a few MB)
// =====================================================================================================
std::filesystem::path path_of(const std::string& utf8) {
	return std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(utf8.data()), utf8.size()));
}
std::string utf8_of(const std::filesystem::path& p) {
	const std::u8string u = p.u8string();
	return std::string(reinterpret_cast<const char*>(u.data()), u.size());
}

std::string file_write(const std::string& req) {
	const Value a = parse(req);
	const Value& path = a.at(0);
	const Value& data = a.at(1);
	if (path.kind != Value::Kind::String || path.text.empty()) throw std::runtime_error("bridge: no file name");
	if (data.kind != Value::Kind::String) throw std::runtime_error("bridge: file data must be base64 text");
	const bool append = a.items.size() > 2 && a.at(2).kind == Value::Kind::Bool && a.at(2).number != 0.0;
	const auto file = path_of(path.text);
	const std::vector<unsigned char> bytes = unbase64(data.text);
	std::ofstream out(file, std::ios::binary | (append ? std::ios::app : std::ios::trunc));
	out.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
	out.close();
	if (!out) throw std::runtime_error("could not write " + path.text);
	return "true";
}

std::string file_read(const std::string& req) {
	const Value a = parse(req);
	const Value& path = a.at(0);
	if (path.kind != Value::Kind::String || path.text.empty()) throw std::runtime_error("bridge: no file name");
	const auto file = path_of(path.text);
	std::error_code ec;
	const auto size = std::filesystem::file_size(file, ec);
	if (ec) throw std::runtime_error("could not open " + path.text);
	if (size > (std::uintmax_t{64} << 20)) throw std::runtime_error(path.text + " is too large for a project");
	std::ifstream in(file, std::ios::binary);
	std::string text(static_cast<std::size_t>(size), '\0');
	in.read(text.data(), static_cast<std::streamsize>(text.size()));
	if (!in) throw std::runtime_error("could not read " + path.text);
	return quote(text);
}

std::string file_size(const std::string& req) {
	const Value a = parse(req);
	std::error_code ec;
	const auto size = std::filesystem::file_size(path_of(a.at(0).text), ec);
	if (ec) throw std::runtime_error("could not open " + a.at(0).text);
	return std::to_string(size);
}

std::string file_read_part(const std::string& req) {
	const Value a = parse(req);
	const double at = a.num(1), n = a.num(2);
	if (!(at >= 0.0) || !(n >= 0.0) || n > double(1 << 30)) throw std::runtime_error("bridge: bad range");
	std::ifstream in(path_of(a.at(0).text), std::ios::binary);
	std::vector<char> bytes(static_cast<std::size_t>(n));
	in.seekg(static_cast<std::streamoff>(at));
	if (!in || !in.read(bytes.data(), static_cast<std::streamsize>(bytes.size()))) throw std::runtime_error("could not read " + a.at(0).text);
	return quote(base64(bytes.data(), bytes.size()));
}

// =====================================================================================================
// Thread pool
// =====================================================================================================
Pool::Pool(std::size_t n) {
	for (std::size_t k = 0; k < std::max<std::size_t>(1, n); ++k)
		workers.emplace_back([this] {
			while (true) {
				std::function<void()> job;
				{
					std::unique_lock<std::mutex> g(m);
					cv.wait(g, [this] { return stopping || !jobs.empty(); });
					if (stopping) return;
					job = std::move(jobs.front());
					jobs.pop_front();
				}
				job();
			}
		});
}

Pool::~Pool() {
	{
		std::lock_guard<std::mutex> g(m);
		stopping = true;
		jobs.clear();
	}
	cv.notify_all();
	for (auto& t : workers) t.join();
}

void Pool::post(std::function<void()> job) {
	{
		std::lock_guard<std::mutex> g(m);
		if (stopping) return;
		jobs.push_back(std::move(job));
	}
	cv.notify_one();
}

std::size_t thread_count() {
	const unsigned hw = std::thread::hardware_concurrency();
	return std::max<std::size_t>(2, hw > 1 ? hw - 1 : 2);
}

} // namespace bridge
