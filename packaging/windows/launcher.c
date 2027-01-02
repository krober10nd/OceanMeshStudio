/* OceanMeshStudio.exe: starts the viewer with the Python beside it, without a console window, and waits for it.
   A file given (Open with) is passed on.  Author: Keith Roberts. */
#define UNICODE
#define _UNICODE
#include <windows.h>
#include <wchar.h>

int WINAPI wWinMain(HINSTANCE a, HINSTANCE b, PWSTR given, int show)
{
    static wchar_t here[32768], exe[32768], line[65536];
    STARTUPINFOW si = { sizeof si };
    PROCESS_INFORMATION pi;
    DWORD code = 1;
    wchar_t *cut;
    (void)a; (void)b; (void)show;
    if (!GetModuleFileNameW(NULL, here, 32768) || !(cut = wcsrchr(here, L'\\')))
        return 1;
    *cut = 0;
    swprintf_s(exe, 32768, L"%ls\\python\\pythonw.exe", here);
    swprintf_s(line, 65536, L"\"%ls\" -I -m oceanmeshstudio app %ls", exe, given);
    if (CreateProcessW(exe, line, NULL, NULL, FALSE, 0, NULL, NULL, &si, &pi)) {
        AllowSetForegroundWindow(pi.dwProcessId);
        WaitForSingleObject(pi.hProcess, INFINITE);
        GetExitCodeProcess(pi.hProcess, &code);
        CloseHandle(pi.hThread);
        CloseHandle(pi.hProcess);
    }
    if (code)
        MessageBoxW(NULL, L"OceanMeshStudio could not start, or ended with an error.\n\nWhat happened is in the folder .cache\\oceanmeshstudio\\logs of your user folder, in app.log.",
                    L"OceanMeshStudio", MB_ICONERROR);
    return (int)code;
}
