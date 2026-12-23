# audPhys Studio for the desktop

The studio in a native window, with the physics engine running natively on every core but one, instead
of in WebAssembly workers. The page is the same as the web version (`../web`), compiled into the
program. Projects and exports (WAV, MIDI) are saved where you choose in the system's file dialogs; the
working copy of the song, your custom instruments and the recent-projects list are kept in your data
folder:

- Windows: `%APPDATA%\audPhys Studio\`
- Linux and macOS: `~/.config/audphys-studio/`

```
main.cpp           the window (webview library: WebView2 on Windows, WebKitGTK on Linux, WebKit on macOS),
                   the file dialogs (Windows' common dialogs, GTK's file chooser), the self-test
bridge.hpp/.cpp    what the page calls: render, room, pattern, catalogue, storage, file read/write; JSON in,
                   base64 audio out; the thread pool
bridge_check.cpp   checks the bridge without a window (builds everywhere, no webview needed)
engine_id.cmake    names the engine's build, for saved notes and instrument renders
embed.cmake        inlines ../web/index.html, daw.css and daw.js into one page, as a C++ byte array
```

## Build on Windows (MSYS2 UCRT64)

Once, in the MSYS2 UCRT64 terminal:

```
pacman -Syu      # update MSYS2's package list first; if it closes the terminal, reopen it and run it again
pacman -S mingw-w64-ucrt-x86_64-webview mingw-w64-ucrt-x86_64-webview2-loader
```

"target not found" for either package means the package list is out of date: run `pacman -Syu`.

Then, from the repository root, in PowerShell or the MSYS2 terminal:

```
cmake -S . -B build -G "MinGW Makefiles"
cmake --build build -j
```

`-G "MinGW Makefiles"` matters: without it, a CMake run from PowerShell on a computer with Visual Studio
picks Visual Studio's compiler, and the desktop studio is not built (MSYS2's webview is for its MinGW
compiler). A build folder keeps the compiler it was first configured with: to switch, delete it
(`Remove-Item -Recurse -Force build` in PowerShell, `rm -rf build` in MSYS2) and configure again.

Check that the configure step did not warn "the desktop studio (audphys_studio) will NOT be built", and
that `build` now holds `audphys_studio.exe`. Then:

```
.\build\audphys_studio.exe --self-test | Out-Host    # PowerShell
./build/audphys_studio.exe --self-test               # MSYS2 terminal
```

The self-test renders the demo (all of it: about half a minute); saves, reopens and exports it to a
temporary folder (project, mix, stems, MIDI); prints a report ending in "self-test passed". It uses a
scratch data folder of its own, so your working song and recent projects are left as they were.
(In PowerShell, `| Out-Host` makes it wait for the program and print the report.)
`.\build\audphys_studio.exe` alone opens the studio.

`audphys_studio.exe` is linked statically: it runs on its own, outside the MSYS2 terminal. It needs the
WebView2 runtime, which Windows 10 and 11 include. `--devtools` opens it with the browser's developer
tools enabled (right-click > Inspect). The macOS build has no file dialogs yet: there, Save and Export
report that they are not available.

If the configure step warns that the desktop studio will not be built, CMake did not find the webview
package: install it as above (CMake looks for it beside the compiler, `C:\msys64\ucrt64`), or point CMake
at a copy of its source with `-D AUDPHYS_WEBVIEW_SOURCE=<path to webview>`
(https://github.com/webview/webview, version 0.12).

"Could NOT find MSWebView2" means Microsoft's `WebView2.h` is missing: it comes with
`mingw-w64-ucrt-x86_64-webview2-loader` (installed as `C:\msys64\ucrt64\include\WebView2.h`), where CMake
looks for it. Elsewhere, pass its folder's parent with `-D MSWebView2_ROOT=<folder>`.

## Build on Linux

```
sudo apt install libwebkit2gtk-4.1-dev            # Debian / Ubuntu
git clone --branch 0.12.0 https://github.com/webview/webview.git ../webview
cmake -S . -B build -D AUDPHYS_WEBVIEW_SOURCE=../webview && cmake --build build -j
./build/audphys_studio --self-test
```

## How it works

The page asks the program for work through functions the window library adds to it
(`window.audphysRender(...)` and the others listed in `bridge.hpp`); each returns a promise. The page's
engine pool (`engine.startNative` in `../web/daw.js`) keeps one note in flight per native thread; the
program renders it on its thread pool with `daw::render` and replies with the samples as base64. In the
browser the same pool sends the notes to WebAssembly workers instead. The instruments' caches (tunings,
designs) are shared by all threads and locked (`Cache` in `../engine/instruments.cpp`);
`daw_bridge_check` renders a mix of instruments on eight threads at once and requires every sample to
equal rendering them one at a time. Finished notes are kept on
disk and read back the next time (`keep_renders` in `bridge.hpp`; "Saved notes" in ../README.md); the
self-test does not use them.
