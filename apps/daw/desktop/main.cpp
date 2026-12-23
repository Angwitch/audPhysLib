// audPhys Studio for the desktop: the studio's page in a native window (WebView2 on Windows, WebKitGTK
// on Linux, WebKit on macOS), with the physics engine running natively on every core but one instead
// of in WebAssembly. The page is compiled in (studio_page.hpp, generated from apps/daw/web by CMake);
// the working song and custom instruments are kept in the user's data folder (bridge::data_dir), and
// project files and exports go wherever the user picks in the system's file dialogs.
//
//   audphys_studio               open the studio
//   audphys_studio --self-test   open it, render the demo song, save, reopen and export it to a temporary
//                                folder, print what happened, close
//   audphys_studio --devtools    open it with the browser developer tools enabled

#include "bridge.hpp"
#include "studio_page.hpp"

#if __has_include(<webview/webview.h>)
#include <webview/webview.h>
#else
#include <webview.h>
#endif

#include <atomic>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>

#ifdef _WIN32
#include <windows.h>
#include <commdlg.h>
#elif defined(__linux__) || defined(__FreeBSD__)
#include <gtk/gtk.h>
#define AUDPHYS_GTK 1
#endif

namespace {

// Run once the page has loaded: waits for the demo to render, then reports through audphysReport
const char* SELF_TEST = R"JS(
(function () {
  const errors = [];
  window.addEventListener('error', (e) => errors.push(String(e.message)));
  window.addEventListener('unhandledrejection', (e) => errors.push(String(e.reason && e.reason.message || e.reason)));
  const t0 = performance.now();
  // the data folder: write, read back, remove
  const storage = async () => {
    await window.audphysStoreSave('audphys-self-test', 'saved');
    const back = (await window.audphysStoreLoad())['audphys-self-test'];
    await window.audphysStoreSave('audphys-self-test', null);
    return back === 'saved' && !('audphys-self-test' in (await window.audphysStoreLoad()));
  };
  // a room response through the engine pool
  const room = (e) => new Promise((done) => e.room({ lx: 12, ly: 9, lz: 5, walls: Array(36).fill(0.28), sx: 4, sy: 4, sz: 1.1, mx: 6, my: 6.4, mz: 1.6,
    facing: -1.57, kind: 0, seed: 1, inst: 6, yaw: 0.5 }, (d) => done(d && d.L ? d.L.length : 0)));
  const poll = async () => {
    const s = window.audphysStudio, e = s && s.engine;
    const done = e && e.cat && e.rendered > 0 && e.outstanding() === 0;
    if (done || performance.now() - t0 > 120000) {
      const wall = Math.round(performance.now() - t0);
      let saved = false, ir = 0;
      try { saved = await storage(); } catch (err) { errors.push('storage: ' + err); }
      try { ir = e ? await room(e) : 0; } catch (err) { errors.push('room: ' + err); }
      // save the demo as a project, reopen it, and export the mix, the stems and the notes
      const files = {};
      try {
        const dir = await window.audphysSelfTestDir(), sep = dir.includes('\\') ? '\\' : '/', F = s.files;
        const tracks = s.song.tracks.length;
        files.saved = await F.saveTo(dir + sep + 'Quartet test.audphys');
        await F.openFrom(dir + sep + 'Quartet test.audphys');
        files.reopened = s.song.tracks.length === tracks && s.project.name === 'Quartet test' ? tracks : 0;
        const mix = await F.mixTo(dir + sep + 'mix.wav');
        files.mix_seconds = mix ? Math.round(mix.seconds * 10) / 10 : 0;
        files.mix_peak = mix ? Math.round(mix.peak * 1000) / 1000 : 0;
        files.stems = ((await F.stemsTo(dir + sep + 'Quartet test')) || []).length;
        files.midi_bytes = (await F.midiTo(dir + sep + 'notes.mid')) || 0;
        files.dir = dir;
      } catch (err) { errors.push('files: ' + (err && err.message || err)); }
      window.audphysReport(JSON.stringify({
        native: !!(e && e.native), instruments: e && e.cat ? e.cat.length : 0, threads: e ? e.workers.length : 0,
        tracks: s && s.song ? s.song.tracks.map((t) => t.name) : [], rendered: e ? e.rendered : 0,
        engine_ms: e ? Math.round(e.ms) : 0, wall_ms: wall, storage: saved, room_samples: ir, files,
        status: (document.getElementById('status-left') || {}).textContent, errors,
      }));
    } else setTimeout(poll, 250);
  };
  window.addEventListener('load', () => setTimeout(poll, 500));
})();
)JS";

// ---- The system's file dialogs, over the window: the chosen file's path (UTF-8), or "" if cancelled
#ifdef _WIN32
std::wstring widen(const std::string& s) {
	if (s.empty()) return {};
	std::wstring w(static_cast<std::size_t>(MultiByteToWideChar(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), nullptr, 0)), L'\0');
	MultiByteToWideChar(CP_UTF8, 0, s.data(), static_cast<int>(s.size()), w.data(), static_cast<int>(w.size()));
	return w;
}
std::string narrow(const wchar_t* w) {
	const int n = WideCharToMultiByte(CP_UTF8, 0, w, -1, nullptr, 0, nullptr, nullptr);
	std::string s(static_cast<std::size_t>(n > 0 ? n - 1 : 0), '\0');
	WideCharToMultiByte(CP_UTF8, 0, w, -1, s.data(), n, nullptr, nullptr);
	return s;
}
std::string file_dialog(void* owner, bool save, bool many, const std::string& name, const std::string& what, const std::string& ext) {
	// filter: "<what> (*.ext)\0*.ext\0All files\0*.*\0\0"
	std::wstring filter = widen(what + " (*." + ext + ")");
	filter.push_back(L'\0');
	filter += widen("*." + ext);
	filter.push_back(L'\0');
	filter += L"All files";
	filter.push_back(L'\0');
	filter += L"*.*";
	filter.push_back(L'\0');
	std::wstring file = widen(name);
	file.resize(many ? 262144 : 32768, L'\0');  // room for many names
	const std::wstring def = widen(ext);
	OPENFILENAMEW o{};
	o.lStructSize = sizeof o;
	o.hwndOwner = static_cast<HWND>(owner);
	o.lpstrFilter = filter.c_str();
	o.lpstrFile = file.data();
	o.nMaxFile = static_cast<DWORD>(file.size());
	o.lpstrDefExt = def.c_str();
	o.Flags = OFN_PATHMUSTEXIST | OFN_NOCHANGEDIR | (save ? OFN_OVERWRITEPROMPT : OFN_FILEMUSTEXIST) | (many ? OFN_ALLOWMULTISELECT | OFN_EXPLORER : 0);
	if (!(save ? GetSaveFileNameW(&o) : GetOpenFileNameW(&o))) {
		if (CommDlgExtendedError()) throw std::runtime_error("the file dialog could not open");
		return "";
	}
	if (!many) return narrow(file.c_str());
	// several: the folder, then each name, all ending in \0; one: its whole path
	const std::string first = narrow(file.c_str());
	std::string all;
	for (const wchar_t* p = file.c_str() + std::wcslen(file.c_str()) + 1; *p; p += std::wcslen(p) + 1)
		all += (all.empty() ? "" : "\n") + first + (first.back() == '\\' ? "" : "\\") + narrow(p);
	return all.empty() ? first : all;
}
#elif defined(AUDPHYS_GTK)
std::string file_dialog(void* owner, bool save, bool many, const std::string& name, const std::string& what, const std::string& ext) {
	GtkFileChooserNative* d = gtk_file_chooser_native_new(save ? "Save" : "Open", GTK_WINDOW(owner),
		save ? GTK_FILE_CHOOSER_ACTION_SAVE : GTK_FILE_CHOOSER_ACTION_OPEN, save ? "_Save" : "_Open", "_Cancel");
	GtkFileChooser* chooser = GTK_FILE_CHOOSER(d);
	GtkFileFilter* filter = gtk_file_filter_new();
	gtk_file_filter_set_name(filter, (what + " (*." + ext + ")").c_str());
	gtk_file_filter_add_pattern(filter, ("*." + ext).c_str());
	gtk_file_chooser_add_filter(chooser, filter);
	if (save) {
		gtk_file_chooser_set_current_name(chooser, name.c_str());
#if GTK_MAJOR_VERSION < 4
		gtk_file_chooser_set_do_overwrite_confirmation(chooser, TRUE);
#endif
	}
	gtk_file_chooser_set_select_multiple(chooser, many ? TRUE : FALSE);
	// wait for the answer in a loop of our own: the page's call returns once the dialog closes
	struct Wait { GMainLoop* loop; int response; } wait{g_main_loop_new(nullptr, FALSE), GTK_RESPONSE_CANCEL};
	g_signal_connect(d, "response", G_CALLBACK(+[](GtkNativeDialog*, int response, gpointer p) {
		auto* w = static_cast<Wait*>(p);
		w->response = response;
		g_main_loop_quit(w->loop);
	}), &wait);
	gtk_native_dialog_set_modal(GTK_NATIVE_DIALOG(d), TRUE);
	gtk_native_dialog_show(GTK_NATIVE_DIALOG(d));
	g_main_loop_run(wait.loop);
	g_main_loop_unref(wait.loop);
	std::string path;
	if (wait.response == GTK_RESPONSE_ACCEPT && many) {
		auto add = [&path](char* p) { if (p) { path += (path.empty() ? "" : "\n") + std::string(p); g_free(p); } };
#if GTK_MAJOR_VERSION >= 4
		GListModel* files = gtk_file_chooser_get_files(chooser);
		for (guint k = 0; k < g_list_model_get_n_items(files); ++k) {
			GFile* f = G_FILE(g_list_model_get_item(files, k));
			add(g_file_get_path(f));
			g_object_unref(f);
		}
		g_object_unref(files);
#else
		GSList* files = gtk_file_chooser_get_filenames(chooser);
		for (GSList* f = files; f; f = f->next) add(static_cast<char*>(f->data));
		g_slist_free(files);
#endif
	} else if (wait.response == GTK_RESPONSE_ACCEPT) {
#if GTK_MAJOR_VERSION >= 4
		GFile* f = gtk_file_chooser_get_file(chooser);
		char* p = f ? g_file_get_path(f) : nullptr;
		if (f) g_object_unref(f);
#else
		char* p = gtk_file_chooser_get_filename(chooser);
#endif
		if (p) { path = p; g_free(p); }
	}
	g_object_unref(d);
	// a name typed without the extension gets it (Windows' dialog does this itself)
	if (save && !path.empty() && bridge::path_of(path).extension().empty()) path += "." + ext;
	return path;
}
#else
std::string file_dialog(void*, bool, bool, const std::string&, const std::string&, const std::string&) {
	throw std::runtime_error("file dialogs are not available in this build yet");
}
#endif

// For --self-test: a fresh folder for the saved project and the exports
std::filesystem::path self_test_dir() {
	const auto dir = std::filesystem::temp_directory_path() / "audphys-studio-self-test";
	std::error_code ec;
	std::filesystem::remove_all(dir, ec);
	std::filesystem::create_directories(dir);
	return dir;
}
// The first bytes of a file, to check what the self-test wrote
std::string head_of(const std::filesystem::path& p, std::size_t n) {
	std::ifstream in(p, std::ios::binary);
	std::string s(n, '\0');
	in.read(s.data(), static_cast<std::streamsize>(n));
	return in ? s : std::string();
}

int run(bool self_test, bool devtools) {
	// the self-test keeps its working song, settings and test project out of the user's data folder, and
	// starts as a new user would (the demo song)
	if (self_test) {
		const auto scratch = std::filesystem::temp_directory_path() / "audphys-studio-self-test-data";
		std::error_code ec;
		std::filesystem::remove_all(scratch, ec);
		std::filesystem::create_directories(scratch);
		bridge::set_data_dir(scratch);
	} else {
		bridge::keep_renders(bridge::engine_id());
	}
	webview::webview w(devtools, nullptr);
	w.set_title("audPhys Studio");
	w.set_size(1440, 900, WEBVIEW_HINT_NONE);

	auto alive = std::make_shared<std::atomic<bool>>(true);
	auto pool = std::make_unique<bridge::Pool>(bridge::thread_count());
	const std::size_t threads = pool->size();

	// Slow calls run on the pool; the window delivers the reply on its own thread
	auto async = [&](const char* name, std::string (*fn)(const std::string&)) {
		w.bind(name, [&w, &pool, alive, fn](const std::string& id, const std::string& req, void*) {
			pool->post([&w, alive, fn, id, req] {
				std::string out;
				int status = 0;
				try {
					out = fn(req);
				} catch (const std::exception& e) {
					status = 1;
					out = bridge::quote(e.what());
				}
				if (*alive) w.resolve(id, status, out);
			});
		}, nullptr);
	};
	async("audphysRender", bridge::render);
	async("audphysRoom", bridge::room);
	async("audphysPattern", bridge::pattern);
	async("audphysFileReadPart", bridge::file_read_part);
	// Quick calls answer at once
	w.bind("audphysCatalogue", [](const std::string& req) { return bridge::catalogue(req); });
	w.bind("audphysEngine", [](const std::string&) { return bridge::quote(bridge::engine_id()); });
	w.bind("audphysThreads", [threads](const std::string&) { return std::to_string(threads); });
	w.bind("audphysStoreLoad", [](const std::string& req) {
		try { return bridge::store_load(req); } catch (const std::exception&) { return std::string("{}"); }
	});
	w.bind("audphysStoreSave", [](const std::string& req) {
		try { return bridge::store_save(req); } catch (const std::exception& e) { return bridge::quote(e.what()); }
	});

	// Files: the dialogs need the window's thread; writes and reads are quick (exports come in pieces)
	auto on_window = [&](const char* name, std::string (*fn)(webview::webview&, const std::string&)) {
		w.bind(name, [&w, fn](const std::string& id, const std::string& req, void*) {
			std::string out;
			int status = 0;
			try {
				out = fn(w, req);
			} catch (const std::exception& e) {
				status = 1;
				out = bridge::quote(e.what());
			}
			w.resolve(id, status, out);
		}, nullptr);
	};
	// audphysFileDialog("save" | "open", suggested name, what the files are, extension) -> path or "";
	// "open-many" lets several files be chosen: their paths, one per line
	on_window("audphysFileDialog", [](webview::webview& w, const std::string& req) {
		const bridge::Value a = bridge::parse(req);
		const auto window = w.window();
		return bridge::quote(file_dialog(window.ok() ? window.value() : nullptr, a.at(0).text == "save", a.at(0).text == "open-many", a.at(1).text, a.at(2).text, a.at(3).text));
	});
	on_window("audphysFileWrite", [](webview::webview&, const std::string& req) { return bridge::file_write(req); });
	on_window("audphysFileRead", [](webview::webview&, const std::string& req) { return bridge::file_read(req); });
	on_window("audphysFileSize", [](webview::webview&, const std::string& req) { return bridge::file_size(req); });
	w.bind("audphysSetTitle", [&w](const std::string& req) {
		try { w.set_title(bridge::parse(req).at(0).text); } catch (const std::exception&) { /* keep the old title */ }
		return std::string("true");
	});

	int result = 0;
	if (self_test) {
		w.bind("audphysSelfTestDir", [](const std::string&) { return bridge::quote(bridge::utf8_of(self_test_dir())); });
		w.bind("audphysReport", [&w, &result](const std::string& req) {
			const bridge::Value a = bridge::parse(req);
			const std::string report = a.at(0).text;
			std::printf("%s\n", report.c_str());
			std::fflush(stdout);
			const bridge::Value r = bridge::parse(report);
			auto field = [&r](const char* k) { const auto f = r.fields.find(k); return f == r.fields.end() ? 0.0 : f->second.number; };
			const auto errors = r.fields.find("errors");
			// what the page says it wrote, and what is on disk
			const auto fs = r.fields.find("files");
			bool files_ok = false;
			if (fs != r.fields.end() && fs->second.fields.count("dir")) {
				const auto& f = fs->second.fields;
				const auto dir = bridge::path_of(f.at("dir").text);
				auto num = [&f](const char* k) { const auto i = f.find(k); return i == f.end() ? 0.0 : i->second.number; };
				std::size_t stems = 0;
				for (const auto& e : std::filesystem::directory_iterator(dir))
					if (e.path().extension() == ".wav" && e.path().filename() != "mix.wav" && head_of(e.path(), 4) == "RIFF") ++stems;
				const bool project = head_of(dir / "Quartet test.audphys", 28).find("audphys-project") != std::string::npos;
				const std::string h = head_of(dir / "mix.wav", 12);
				const bool wav = h.size() == 12 && h.substr(0, 4) == "RIFF" && h.substr(8) == "WAVE" && std::filesystem::file_size(dir / "mix.wav") > 48000 * 6;
				const bool midi = head_of(dir / "notes.mid", 4) == "MThd";
				std::printf("files: project %s, reopened %g tracks, mix %s (%g s, peak %g), %zu stems, MIDI %s\n", project ? "ok" : "MISSING",
				            num("reopened"), wav ? "ok" : "BAD", num("mix_seconds"), num("mix_peak"), stems, midi ? "ok" : "BAD");
				files_ok = project && wav && midi && num("reopened") > 0 && num("mix_peak") > 0.01 && stems == static_cast<std::size_t>(num("stems")) && stems > 0;
			}
			const bool ok = field("native") > 0 && field("rendered") > 0 && field("storage") > 0 && field("room_samples") > 0 && files_ok &&
			                errors != r.fields.end() && errors->second.items.empty();
			std::printf("%s\n", ok ? "self-test passed" : "self-test FAILED");
			result = ok ? 0 : 1;
			w.terminate();
			return std::string("true");
		});
		w.init(SELF_TEST);
	}

	w.set_html(std::string(reinterpret_cast<const char*>(studio_page), studio_page_size));
	w.run();
	*alive = false;
	pool.reset();  // waits for renders in flight; their replies are dropped
	return result;
}

bool has_arg(const std::string& args, const char* flag) { return args.find(flag) != std::string::npos; }

} // namespace

#ifdef _WIN32
int WINAPI WinMain(HINSTANCE, HINSTANCE, LPSTR cmd, int) {
	const std::string args = cmd ? cmd : "";
	const bool self_test = has_arg(args, "--self-test");
	if (self_test) {
		// Print where it was started from: into a pipe or file if it was given one (MSYS2's terminal,
		// PowerShell's "| Out-Host"), otherwise into the console window it was started from
		const HANDLE out = GetStdHandle(STD_OUTPUT_HANDLE);
		const bool given = out && out != INVALID_HANDLE_VALUE && GetFileType(out) != FILE_TYPE_UNKNOWN;
		if (!given && AttachConsole(ATTACH_PARENT_PROCESS)) {
			std::freopen("CONOUT$", "w", stdout);
			std::freopen("CONOUT$", "w", stderr);
		}
	}
	return run(self_test, has_arg(args, "--devtools"));
}
#else
int main(int argc, char** argv) {
	std::string args;
	for (int k = 1; k < argc; ++k) args += std::string(argv[k]) + " ";
	return run(has_arg(args, "--self-test"), has_arg(args, "--devtools"));
}
#endif
