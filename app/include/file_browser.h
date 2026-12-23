#ifndef ATG_ENGINE_SIM_FILE_BROWSER_H
#define ATG_ENGINE_SIM_FILE_BROWSER_H

#include <atomic>
#include <string>
#include <thread>

// The desktop's own dialog to pick an engine's script with, open beside the app while that runs on. It is asked for from
// the desktop's portal (as Flatpaks and SDL 3 do), or where there is none, from kdialog or zenity.
class FileBrowser {
    public:
        ~FileBrowser() { close(); }

        // Opens it in the folder of a file, such as the engine that is open. x11Window is the window it belongs to, 0 without one (or on Wayland).
        void open(const std::string &beside, unsigned long x11Window);
        void close();
        bool isOpen() const { return m_thread.joinable(); }

        // Once it is closed: true, with the file picked, or with an empty path where none was. *error says why it didn't open.
        bool take(std::string *path, std::string *error);

    private:
        void run(const std::string &beside, unsigned long x11Window);

        std::thread m_thread;
        std::atomic<bool> m_stop{ false }, m_done{ false };
        std::string m_path, m_error;    // the thread's until m_done
};

#endif /* ATG_ENGINE_SIM_FILE_BROWSER_H */
