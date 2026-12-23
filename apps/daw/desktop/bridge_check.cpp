// Checks the desktop studio's bridge without a window: JSON in, base64 out, the calls against the engine
// called directly, many notes rendered at once on the thread pool (identical to rendering them one by
// one: the engine's shared caches are safe), and the data folder.
#include "bridge.hpp"
#include "instruments.hpp"
#include "studio.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

namespace {
int failures = 0;
void check(bool ok, const char* what) {
	std::printf("  %s  %s\n", ok ? "ok  " : "FAIL", what);
	if (!ok) ++failures;
}
bool throws(const std::string& json) {
	try { bridge::parse(json); } catch (const std::exception&) { return true; }
	return false;
}
std::vector<float> floats(const std::string& b64) {
	const auto bytes = bridge::unbase64(b64);
	std::vector<float> x(bytes.size() / sizeof(float));
	std::memcpy(x.data(), bytes.data(), x.size() * sizeof(float));
	return x;
}
} // namespace

int main() {
	std::printf("JSON\n");
	{
		const auto v = bridge::parse(R"([1, -2.5e3, [0.1, 2], "a\"b\\c\u00e9\ud83c\udfb5", true, null, {"k": [3]}])");
		check(v.num(0) == 1.0 && v.num(1) == -2500.0, "numbers");
		check(v.at(2).numbers() == std::vector<double>{ 0.1, 2.0 }, "nested array");
		check(v.at(3).text == "a\"b\\c\xc3\xa9\xf0\x9f\x8e\xb5", "string escapes, \\u and surrogate pairs to UTF-8");
		check(v.at(4).number == 1.0 && v.at(5).kind == bridge::Value::Kind::Null, "literals");
		check(v.at(6).fields.at("k").num(0) == 3.0, "object");
		check(throws("[1, 2") && throws("[1,]") && throws("\"open") && throws("[1] x") && throws("[\"\\q\"]"), "malformed input is refused");
		check(bridge::parse(bridge::quote("tab\there \"q\" \x01")).text == "tab\there \"q\" \x01", "quote round trip");
	}

	std::printf("Base64\n");
	{
		std::mt19937 rng(7);
		bool ok = true;
		for (std::size_t n = 0; n < 40; ++n) {
			std::vector<unsigned char> b(n);
			for (auto& x : b) x = (unsigned char)(rng() & 0xFF);
			ok = ok && bridge::unbase64(bridge::base64(b.data(), b.size())) == b;
		}
		check(ok, "round trip, lengths 0-39");
		check(bridge::base64("Man", 3) == "TWFu" && bridge::base64("Ma", 2) == "TWE=" && bridge::base64("M", 1) == "TQ==", "known encodings");
	}

	std::printf("Calls against the engine\n");
	{
		const auto cat = bridge::parse(bridge::catalogue("[]"));
		check(cat.items.size() == daw::catalogue().size(), "catalogue");
		const double P[daw::MAX_PARAMS] = { 1.0, 0.125, 0.6, 1.0, 1.0, 2.0, 1.0, 0.0 };
		const auto direct = daw::render(0, 60, 0.75, 0.5, P, nullptr);
		const auto r = bridge::parse(bridge::render("[0, 60, 0.75, 0.5, [1, 0.125, 0.6, 1, 1, 2, 1], [0, 0]]"));
		check(floats(r.fields.at("L").text) == direct.left && floats(r.fields.at("R").text) == direct.right, "render: same samples as daw::render");
		// a violin note with a slide on its pitch line
		const int violin = 6;
		daw::Expression e;
		e.pitch = { { 0.3, 0.0 }, { 0.5, 100.0 } };
		const double V[daw::MAX_PARAMS] = { 0.1, 1.0, 0.8, 1.0, 0.328, 1.0, 0.0, 0.0 };
		const auto vd = daw::render(violin, 69, 0.75, 1.0, V, &e);
		const auto vr = bridge::parse(bridge::render("[6, 69, 0.75, 1.0, [0.1, 1, 0.8, 1, 0.328, 1], [2, 0.3, 0, 0.5, 100, 0]]"));
		check(floats(vr.fields.at("L").text) == vd.left, "render with a pitch line");
		// walls: carpet on the floor, hard elsewhere, given surface by surface as the page sends them
		std::string walls = "[";
		daw::Walls w = daw::flat_walls(0.05);
		w[4] = { 0.02, 0.06, 0.14, 0.37, 0.60, 0.65 };
		for (int s = 0; s < daw::SURFACES; ++s)
			for (int o = 0; o < daw::OCTAVES; ++o) walls += (s || o ? "," : "") + std::to_string(w[std::size_t(s)][std::size_t(o)]);
		walls += "]";
		const auto room = bridge::parse(bridge::room("[12, 9, 5, " + walls + ", 4, 4, 1.1, 6, 6.4, 1.6, -1.5708, 0, 3, 6, 0.5]"));
		const auto rd = daw::room_response({ 12, 9, 5, w, 4, 4, 1.1, 6, 6.4, 1.6, -1.5708, 0, 3, 6, 0.5 });
		check(floats(room.fields.at("L").text) == rd.left && std::abs(room.fields.at("t60").number - rd.t60) < 1e-5, "room response");
		bool short_walls = false;
		try { bridge::room("[12, 9, 5, [0.1, 0.2], 4, 4, 1.1, 6, 6.4, 1.6, -1.5708, 0, 3, 6, 0.5]"); } catch (const std::exception&) { short_walls = true; }
		check(short_walls, "walls with the wrong count are refused");
		const auto pat = bridge::parse(bridge::pattern("[7, 0.1]"));
		check(pat.fields.at("data").items.size() == 4 * 72 && !pat.fields.at("summary").text.empty(), "radiation pattern");
		bool refused = false;
		try { bridge::render("[42, 60, 0.7, 0.5, [], [0, 0]]"); } catch (const std::exception&) { refused = true; }
		check(refused, "an unknown instrument is refused");
	}

	std::printf("Many notes at once\n");
	{
		// a mix that exercises every shared cache: bowed intonation, guitar tuning, marimba bars, glockenspiel
		// lengths, clarinet calibration, a timpani of another size, drum and hi-hat designs
		struct Job { std::string req; std::string out; };
		std::vector<Job> jobs;
		const char* reqs[] = {
			"[6, 69, 0.75, 1.0, [0.1, 1, 0.8, 1, 0.328, 1], [0, 0]]", "[7, 55, 0.7, 1.0, [0.1, 1, 0.8, 1, 0.38, 1], [0, 0]]",
			"[8, 43, 0.7, 1.0, [0.1, 1, 0.8, 1, 0.69, 1.1], [0, 0]]", "[1, 47, 0.8, 0.5, [0.15, 0.35, 1, 1.1, 0.65, 1, 1], [0, 0]]",
			"[2, 60, 0.8, 0.5, [0.45, 0.38, 0.008, 1, 1.2], [0, 0]]", "[3, 88, 0.8, 0.5, [0.7, 0.45, 2e-4, 1, 7, 30], [0, 0]]",
			"[5, 62, 0.8, 1.0, [0.35, 1, 0.2, 7.0, 1.1], [0, 0]]", "[4, 45, 0.8, 0.5, [0.4, 0.75, 1e-3, 1.05, 1, 1], [0, 0]]",
			"[0, 48, 0.8, 0.5, [1, 0.125, 0.6, 0.8, 1, 2, 1], [0, 0]]", "[11, 55, 0.8, 0, [0.6, 0.2, 14, 0.5, 1, 14, 6, 0.9], [0, 0]]",
			"[13, 46, 0.8, 0.3, [0.75, 0.85, 4e-4, 60, 0, 14, 1.1], [0, 0]]" };
		for (int round = 0; round < 3; ++round)
			for (const char* r : reqs) jobs.push_back({ r, {} });
		std::atomic<int> done{ 0 };
		const auto t0 = std::chrono::steady_clock::now();
		{
			bridge::Pool pool(8);
			for (auto& j : jobs) pool.post([&j, &done] { j.out = bridge::render(j.req); ++done; });
			while (done < int(jobs.size())) std::this_thread::sleep_for(std::chrono::milliseconds(5));
		}
		const double parallel = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		bool same = true;
		for (const auto& j : jobs) {
			const auto a = bridge::parse(j.out), b = bridge::parse(bridge::render(j.req));
			same = same && a.fields.at("L").text == b.fields.at("L").text && a.fields.at("R").text == b.fields.at("R").text;
		}
		check(same, "33 notes on 8 threads: every sample identical to rendering them one at a time");
		std::printf("        (%.1f s on 8 threads, %u cores)\n", parallel, std::thread::hardware_concurrency());
	}

	std::printf("Data folder\n");
	{
		const auto dir = std::filesystem::temp_directory_path() / "audphys-bridge-check";
		std::filesystem::remove_all(dir);
		bridge::set_data_dir(dir);
		check(bridge::store_load("[]") == "{}", "empty when nothing is saved");
		bridge::store_save(R"(["audphys-studio-song-v2", "{\"tempo\": 72, \"name\": \"Quartet \u00e9\"}"])");
		bridge::store_save(R"(["audphys-studio-instruments", "[]"])");
		const auto all = bridge::parse(bridge::store_load("[]"));
		check(all.fields.size() == 2 && bridge::parse(all.fields.at("audphys-studio-song-v2").text).fields.at("tempo").number == 72.0,
		      "saved text comes back");
		check(bridge::parse(all.fields.at("audphys-studio-song-v2").text).fields.at("name").text == "Quartet \xc3\xa9", "non-ASCII text survives");
		bridge::store_save(R"(["audphys-studio-instruments", null])");
		check(bridge::parse(bridge::store_load("[]")).fields.size() == 1, "null removes a key");
		bool refused = false;
		try { bridge::store_save(R"(["../escape", "x"])"); } catch (const std::exception&) { refused = true; }
		check(refused && !std::filesystem::exists(dir.parent_path() / "escape.json"), "a key cannot leave the data folder");
		std::filesystem::remove_all(dir);
	}

	std::printf("Saved notes\n");
	{
		const auto dir = std::filesystem::temp_directory_path() / "audphys-bridge-notes";
		std::filesystem::remove_all(dir);
		bridge::set_data_dir(dir);
		auto files = [&] {
			std::vector<std::filesystem::path> f;
			for (const auto& e : std::filesystem::recursive_directory_iterator(bridge::render_dir())) if (e.is_regular_file()) f.push_back(e.path());
			return f;
		};
		auto left = [](const std::string& reply) { return bridge::parse(reply).fields.at("L").text; };
		auto both = [](const std::string& reply) { const auto r = bridge::parse(reply); return r.fields.at("L").text + r.fields.at("R").text; };
		const std::string note = "[6, 69, 0.75, 0.5, [0.1, 1, 0.8, 1, 0.328, 1], [2, 0.1, 0, 0.3, 100, 1, 0, 0.6]]";
		const std::string other = "[6, 69, 0.75, 0.5, [0.1, 1, 0.8, 1, 0.328, 1], [2, 0.1, 0, 0.3, 100.00000000000001, 1, 0, 0.6]]";
		std::filesystem::create_directories(dir);
		const std::string fresh = both(bridge::render(note));
		check(!std::filesystem::exists(bridge::render_dir()), "nothing is kept until it is asked for");
		bridge::keep_renders("one");
		const std::string once = note.substr(0, note.size() - 1) + ", true]";
		check(both(bridge::render(once)) == fresh && files().empty(), "a note asked for once is not saved");
		check(both(bridge::render(note)) == fresh && files().size() == 1, "the first time: rendered and saved");
		check(both(bridge::render(note)) == fresh && files().size() == 1, "the second time: read back, every sample identical");
		// change the last sample of the file: a reply that carries the change was read, not rendered
		const auto file = files().at(0);
		const auto size = std::filesystem::file_size(file);
		{ std::fstream f(file, std::ios::binary | std::ios::in | std::ios::out); f.seekp(std::streamoff(size) - 4); const float x = 0.5f; f.write(reinterpret_cast<const char*>(&x), 4); }
		check(both(bridge::render(note)) != fresh && left(bridge::render(note)) == fresh.substr(0, left(bridge::render(note)).size()), "it does come from the file");
		std::filesystem::resize_file(file, size - 4);
		check(both(bridge::render(note)) == fresh && std::filesystem::file_size(file) == size, "a damaged file is rendered again and replaced");
		bridge::render(other);
		check(files().size() == 2, "a pitch line different in its last digit is another note");
		// another note's audio under this note's name (a hash collision) is not played
		const auto now = files();
		const auto second = now[0] == file ? now[1] : now[0];
		std::filesystem::copy_file(second, file, std::filesystem::copy_options::overwrite_existing);
		check(both(bridge::render(note)) == fresh, "a file holding other arguments is not used");
		bridge::keep_renders("two");
		check(files().empty(), "another build's notes are deleted");
		check(both(bridge::render(note)) == fresh && files().size() == 1, "and rendered again");
		bridge::render(other);
		bridge::keep_renders("two", size + size / 2);
		check(files().size() == 1, "past the limit the oldest go");
		std::filesystem::remove_all(dir);
	}

	std::printf("Files\n");
	{
		const auto dir = std::filesystem::temp_directory_path() / "audphys-bridge-files \xc3\xa9";  // a space and an accent
		std::filesystem::remove_all(dir);
		std::filesystem::create_directories(dir);
		const std::string path = bridge::utf8_of(dir / "song.audphys");
		const std::string text = "{\"name\": \"Quartet \xc3\xa9\", \"line\": \"a\\nb\"}";
		bridge::file_write("[" + bridge::quote(path) + "," + bridge::quote(bridge::base64(text.data(), text.size())) + ", false]");
		check(bridge::parse(bridge::file_read("[" + bridge::quote(path) + "]")).text == text, "a project written and read back");
		// in pieces, the way the page sends a large export; a new write replaces the file
		std::vector<unsigned char> bytes(1000);
		for (std::size_t k = 0; k < bytes.size(); ++k) bytes[k] = static_cast<unsigned char>(k * 7);
		const std::string wav = bridge::utf8_of(dir / "mix.wav");
		for (int piece = 0; piece < 4; ++piece)
			bridge::file_write("[" + bridge::quote(wav) + "," + bridge::quote(bridge::base64(bytes.data() + 250 * piece, 250)) + "," + (piece ? "true" : "false") + "]");
		std::vector<unsigned char> back(std::filesystem::file_size(bridge::path_of(wav)));
		std::ifstream f(bridge::path_of(wav), std::ios::binary);
		const bool read = static_cast<bool>(f.read(reinterpret_cast<char*>(back.data()), static_cast<std::streamsize>(back.size())));
		check(read && back == bytes, "an export sent in four pieces arrives whole");
		bridge::file_write("[" + bridge::quote(wav) + "," + bridge::quote(bridge::base64(bytes.data(), 10)) + ", false]");
		check(std::filesystem::file_size(bridge::path_of(wav)) == 10, "writing again replaces the file");
		check(bridge::file_size("[" + bridge::quote(wav) + "]") == "10" &&
		      bridge::unbase64(bridge::parse(bridge::file_read_part("[" + bridge::quote(wav) + ", 3, 4]")).text) == std::vector<unsigned char>(bytes.begin() + 3, bytes.begin() + 7),
		      "part of a file");
		bool past = false;
		try { bridge::file_read_part("[" + bridge::quote(wav) + ", 8, 4]"); } catch (const std::exception&) { past = true; }
		check(past, "reading past the end is an error");
		bool missing = false;
		try { bridge::file_read("[" + bridge::quote(bridge::utf8_of(dir / "nothing.audphys")) + "]"); } catch (const std::exception&) { missing = true; }
		check(missing, "a missing file is an error, not empty text");
		bool nowhere = false;
		try { bridge::file_write("[" + bridge::quote(bridge::utf8_of(dir / "no" / "such" / "x.wav")) + ", \"AAAA\", false]"); } catch (const std::exception&) { nowhere = true; }
		check(nowhere, "a folder that does not exist is an error");
		std::filesystem::remove_all(dir);
	}

	std::printf("%s\n", failures ? "FAILED" : "all bridge checks passed");
	return failures ? 1 : 0;
}
