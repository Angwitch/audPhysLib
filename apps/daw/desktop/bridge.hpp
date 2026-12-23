#pragma once
// ---- The desktop studio's bridge between its page and the native engine -----------------------------
//
// The page calls window.audphysRender(...) and friends; the window library hands each call over as a
// JSON array of arguments and expects a JSON reply. Everything here is independent of the window, so
// it can be tested on its own (tests: apps/daw/desktop/bridge_check.cpp).
//
//   audphysCatalogue()                                     -> the instruments (daw::catalogue_json)
//   audphysThreads()                                       -> how many notes render at once
//   audphysEngine()                                        -> which build of the engine this is
//   audphysRender(inst, note, vel, hold, params, curve, once)   once: do not save it -> {"L": b64, "R": b64, "ms": ...}
//   audphysRoom(lx, ly, lz, walls, sx, sy, sz, mx, my, mz, facing, kind, seed, inst, yaw)   walls: 36 numbers
//                                                          -> {"L": b64, "R": b64, "t60": ...}
//   audphysPattern(inst, elevation)                        -> {"data": [4 x 72 gains], "summary": "..."}
//   audphysStoreLoad()                                     -> {"<key>": "<text>", ...}
//   audphysStoreSave(key, text)                            -> true
//   audphysFileWrite(path, base64, append)                 -> true   (projects and exports, in pieces)
//   audphysFileRead(path)                                  -> the file's text
//   audphysFileSize(path)                                  -> bytes
//   audphysFileReadPart(path, offset, bytes)               -> base64 (imported instrument renders)
//
// The file dialogs (audphysFileDialog) and the window title belong to the window: see main.cpp.
//
// Audio travels as base64 of little-endian 32-bit floats (a third of the size of JSON numbers).

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <functional>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace bridge {

// ---- Minimal JSON: what the page sends (numbers, strings, arrays; objects and literals for safety)
struct Value {
	enum class Kind { Null, Bool, Number, String, Array, Object } kind = Kind::Null;
	double number = 0.0;
	std::string text;
	std::vector<Value> items;
	std::map<std::string, Value> fields;

	double num(std::size_t i) const;           // items[i] as a number (throws if absent or not a number)
	const Value& at(std::size_t i) const;      // items[i] (throws if absent)
	std::vector<double> numbers() const;       // an array of numbers
};
Value parse(const std::string& json);          // throws std::runtime_error on malformed input
std::string quote(const std::string& s);       // a JSON string literal

std::string base64(const void* data, std::size_t bytes);
std::vector<unsigned char> unbase64(const std::string& s);  // for tests

// ---- The calls (req: the JSON array of arguments; result: JSON text)
std::string catalogue(const std::string& req);
std::string render(const std::string& req);
std::string room(const std::string& req);
std::string pattern(const std::string& req);
std::string store_load(const std::string& req);
std::string store_save(const std::string& req);
std::string file_write(const std::string& req);
std::string file_read(const std::string& req);
std::string file_size(const std::string& req);
std::string file_read_part(const std::string& req);

// A UTF-8 path from the page as a filesystem path (wide on Windows), and back
std::filesystem::path path_of(const std::string& utf8);
std::string utf8_of(const std::filesystem::path& p);

// Where the studio keeps its song and custom instruments: %APPDATA%\audPhys Studio on Windows,
// $XDG_CONFIG_HOME/audphys-studio (or ~/.config/audphys-studio) elsewhere. Overridable for tests.
std::filesystem::path data_dir();
void set_data_dir(const std::filesystem::path& p);

// ---- Saved notes: off until keep_renders is called. render() then keeps each note it computes, sample
// for sample, in a file under render_dir() and reads it back the next time the same note is asked for.
// A file is used only if it was written by the same engine (`engine` names its folder: engine_id()) for exactly the same arguments (all stored in the file and compared). Notes of other builds
// are deleted; past max_bytes the ones unused for longest go first. A file that is missing, damaged or
// cannot be written only means that the note is rendered.
// render_dir: %LOCALAPPDATA%\audPhys Studio\renders on Windows, $XDG_CACHE_HOME (or ~/.cache)
// /audphys-studio/renders elsewhere; inside the data folder when that was set by set_data_dir.
// engine_id: a hash of the engine's sources, compiler and options, made when it is built (engine_id.cmake).
// A change to the page or the window alone leaves it the same.
std::string engine_id();
void keep_renders(const std::string& engine, std::uintmax_t max_bytes = 2'000'000'000);
std::filesystem::path render_dir();

// ---- A fixed set of threads taking jobs in order
class Pool {
public:
	explicit Pool(std::size_t threads);
	~Pool();                                   // finishes the jobs already started, drops the rest
	void post(std::function<void()> job);
	std::size_t size() const { return workers.size(); }
private:
	std::vector<std::thread> workers;
	std::deque<std::function<void()>> jobs;
	std::mutex m;
	std::condition_variable cv;
	bool stopping = false;
};
std::size_t thread_count();                    // all cores but one, at least 2

} // namespace bridge
