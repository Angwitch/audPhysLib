// audPhys Studio for the desktop: the studio's page in a native window (WebView2 on Windows, WebKitGTK
// on Linux, WebKit on macOS), with the physics engine running natively on every core but one instead
// of in WebAssembly. The page is compiled in (studio_page.hpp, generated from apps/daw/web by CMake);
// the song and custom instruments are kept in the user's data folder (bridge::data_dir).
//
//   audphys_studio               open the studio
//   audphys_studio --self-test   open it, render the demo song, print what happened, close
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
#include <memory>
#include <string>

#ifdef _WIN32
#include <windows.h>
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
  const room = (e) => new Promise((done) => e.room({ lx: 12, ly: 9, lz: 5, alpha: 0.28, sx: 4, sy: 4, sz: 1.1, mx: 6, my: 6.4, mz: 1.6,
    facing: -1.57, kind: 0, seed: 1, inst: 6, yaw: 0.5 }, (d) => done(d && d.L ? d.L.length : 0)));
  const poll = async () => {
    const s = window.audphysStudio, e = s && s.engine;
    const done = e && e.cat && e.rendered > 0 && e.outstanding() === 0;
    if (done || performance.now() - t0 > 120000) {
      const wall = Math.round(performance.now() - t0);
      let saved = false, ir = 0;
      try { saved = await storage(); } catch (err) { errors.push('storage: ' + err); }
      try { ir = e ? await room(e) : 0; } catch (err) { errors.push('room: ' + err); }
      window.audphysReport(JSON.stringify({
        native: !!(e && e.native), instruments: e && e.cat ? e.cat.length : 0, threads: e ? e.workers.length : 0,
        tracks: s && s.song ? s.song.tracks.map((t) => t.name) : [], rendered: e ? e.rendered : 0,
        engine_ms: e ? Math.round(e.ms) : 0, wall_ms: wall, storage: saved, room_samples: ir,
        status: (document.getElementById('status-left') || {}).textContent, errors,
      }));
    } else setTimeout(poll, 250);
  };
  window.addEventListener('load', () => setTimeout(poll, 500));
})();
)JS";

int run(bool self_test, bool devtools) {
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
	// Quick calls answer at once
	w.bind("audphysCatalogue", [](const std::string& req) { return bridge::catalogue(req); });
	w.bind("audphysThreads", [threads](const std::string&) { return std::to_string(threads); });
	w.bind("audphysStoreLoad", [](const std::string& req) {
		try { return bridge::store_load(req); } catch (const std::exception&) { return std::string("{}"); }
	});
	w.bind("audphysStoreSave", [](const std::string& req) {
		try { return bridge::store_save(req); } catch (const std::exception& e) { return bridge::quote(e.what()); }
	});

	int result = 0;
	if (self_test) {
		w.bind("audphysReport", [&w, &result](const std::string& req) {
			const bridge::Value a = bridge::parse(req);
			const std::string report = a.at(0).text;
			std::printf("%s\n", report.c_str());
			std::fflush(stdout);
			const bridge::Value r = bridge::parse(report);
			auto field = [&r](const char* k) { const auto f = r.fields.find(k); return f == r.fields.end() ? 0.0 : f->second.number; };
			const auto errors = r.fields.find("errors");
			const bool ok = field("native") > 0 && field("rendered") > 0 && field("storage") > 0 && field("room_samples") > 0 &&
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
	if (self_test && AttachConsole(ATTACH_PARENT_PROCESS)) {  // print to the terminal it was started from
		std::freopen("CONOUT$", "w", stdout);
		std::freopen("CONOUT$", "w", stderr);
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
