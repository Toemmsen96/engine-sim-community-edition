#include "../include/file_browser.h"

#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fcntl.h>
#include <filesystem>
#include <poll.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

extern char **environ;

namespace {
    const char Title[] = "Open an engine";
    const char FilterName[] = "Engine scripts (*.mr)";

    enum class Outcome { Picked, Cancelled, Unavailable };

    // libdbus, which every desktop has, opened as the app runs: neither its headers nor the library are needed to build
    // the app or to start it. These are its types and functions, as in dbus/dbus.h.
    struct DBusConnection;
    struct DBusMessage;
    struct DBusMessageIter { alignas(8) char space[256]; };     // 72 bytes there
    struct DBusError { const char *name, *message; unsigned int flags; void *padding; };

    struct DBus {
        void *library = dlopen("libdbus-1.so.3", RTLD_NOW | RTLD_LOCAL);
        bool isComplete = library != nullptr;

        template <typename T>
        void find(T &function, const char *name) {
            function = isComplete ? reinterpret_cast<T>(dlsym(library, name)) : nullptr;
            isComplete = function != nullptr;
        }

        int (*threadsInit)();
        void (*errorInit)(DBusError *);
        void (*errorFree)(DBusError *);
        DBusConnection *(*getPrivate)(int, DBusError *);
        void (*setExitOnDisconnect)(DBusConnection *, unsigned int);
        void (*closeConnection)(DBusConnection *);
        void (*unrefConnection)(DBusConnection *);
        void (*addMatch)(DBusConnection *, const char *, DBusError *);
        unsigned int (*send)(DBusConnection *, DBusMessage *, unsigned int *);
        void (*flush)(DBusConnection *);
        unsigned int (*readWrite)(DBusConnection *, int);
        DBusMessage *(*popMessage)(DBusConnection *);
        DBusMessage *(*newCall)(const char *, const char *, const char *, const char *);
        void (*unrefMessage)(DBusMessage *);
        unsigned int (*isSignal)(DBusMessage *, const char *, const char *);
        int (*getType)(DBusMessage *);
        unsigned int (*getReplySerial)(DBusMessage *);
        const char *(*getPath)(DBusMessage *);
        void (*initAppend)(DBusMessage *, DBusMessageIter *);
        unsigned int (*appendBasic)(DBusMessageIter *, int, const void *);
        unsigned int (*openContainer)(DBusMessageIter *, int, const char *, DBusMessageIter *);
        unsigned int (*closeContainer)(DBusMessageIter *, DBusMessageIter *);
        unsigned int (*initIter)(DBusMessage *, DBusMessageIter *);
        int (*argType)(DBusMessageIter *);
        void (*recurse)(DBusMessageIter *, DBusMessageIter *);
        void (*getBasic)(DBusMessageIter *, void *);
        unsigned int (*next)(DBusMessageIter *);

        DBus() {
            find(threadsInit, "dbus_threads_init_default");
            find(errorInit, "dbus_error_init");
            find(errorFree, "dbus_error_free");
            find(getPrivate, "dbus_bus_get_private");
            find(setExitOnDisconnect, "dbus_connection_set_exit_on_disconnect");
            find(closeConnection, "dbus_connection_close");
            find(unrefConnection, "dbus_connection_unref");
            find(addMatch, "dbus_bus_add_match");
            find(send, "dbus_connection_send");
            find(flush, "dbus_connection_flush");
            find(readWrite, "dbus_connection_read_write");
            find(popMessage, "dbus_connection_pop_message");
            find(newCall, "dbus_message_new_method_call");
            find(unrefMessage, "dbus_message_unref");
            find(isSignal, "dbus_message_is_signal");
            find(getType, "dbus_message_get_type");
            find(getReplySerial, "dbus_message_get_reply_serial");
            find(getPath, "dbus_message_get_path");
            find(initAppend, "dbus_message_iter_init_append");
            find(appendBasic, "dbus_message_iter_append_basic");
            find(openContainer, "dbus_message_iter_open_container");
            find(closeContainer, "dbus_message_iter_close_container");
            find(initIter, "dbus_message_iter_init");
            find(argType, "dbus_message_iter_get_arg_type");
            find(recurse, "dbus_message_iter_recurse");
            find(getBasic, "dbus_message_iter_get_basic");
            find(next, "dbus_message_iter_next");
            if (isComplete) threadsInit();
        }
    };

    // "file:///home/a%20b.mr" as a path; empty for what isn't a file here.
    std::string pathOf(const std::string &uri) {
        const std::string scheme = "file://";
        if (uri.compare(0, scheme.size(), scheme) != 0) return "";
        const size_t root = uri.find('/', scheme.size());
        if (root == std::string::npos) return "";
        std::string path;
        for (size_t i = root; i < uri.size(); ++i) {
            unsigned int c = 0;
            if (uri[i] == '%' && i + 2 < uri.size() && std::sscanf(uri.substr(i + 1, 2).c_str(), "%2x", &c) == 1) {
                path += static_cast<char>(c);
                i += 2;
            }
            else {
                path += uri[i];
            }
        }
        return path;
    }

    // Asks org.freedesktop.portal.FileChooser: its reply names a request, whose Response signal then brings the file.
    Outcome askPortal(const std::string &folder, unsigned long x11Window, const std::atomic<bool> &stop, std::string *path) {
        static DBus bus;
        if (!bus.isComplete) return Outcome::Unavailable;

        DBusError error;
        bus.errorInit(&error);
        DBusConnection *connection = bus.getPrivate(0 /* the session's */, &error);
        bus.errorFree(&error);
        if (connection == nullptr) return Outcome::Unavailable;
        bus.setExitOnDisconnect(connection, 0);
        // Before the call, or a quick answer would be missed.
        bus.addMatch(connection, "type='signal',interface='org.freedesktop.portal.Request',member='Response'", nullptr);

        const char Portal[] = "org.freedesktop.portal.Desktop";
        DBusMessage *call = bus.newCall(
            Portal, "/org/freedesktop/portal/desktop", "org.freedesktop.portal.FileChooser", "OpenFile");
        DBusMessageIter arguments, options;
        bus.initAppend(call, &arguments);
        char parent[32] = "";
        if (x11Window != 0) std::snprintf(parent, sizeof(parent), "x11:%lx", x11Window);
        const char *text = parent;
        bus.appendBasic(&arguments, 's', &text);
        text = Title;
        bus.appendBasic(&arguments, 's', &text);
        bus.openContainer(&arguments, 'a', "{sv}", &options);
        // An option: its name, and its value of some type, which `write` fills in.
        const auto option = [&](const char *name, const char *type, const auto &write) {
            DBusMessageIter entry, value;
            bus.openContainer(&options, 'e', nullptr, &entry);
            bus.appendBasic(&entry, 's', &name);
            bus.openContainer(&entry, 'v', type, &value);
            write(&value);
            bus.closeContainer(&entry, &value);
            bus.closeContainer(&options, &entry);
        };
        option("current_folder", "ay", [&](DBusMessageIter *value) {
            // With the zero at its end.
            DBusMessageIter bytes;
            bus.openContainer(value, 'a', "y", &bytes);
            for (size_t i = 0; i <= folder.size(); ++i) {
                const unsigned char c = static_cast<unsigned char>(folder.c_str()[i]);
                bus.appendBasic(&bytes, 'y', &c);
            }
            bus.closeContainer(value, &bytes);
        });
        option("filters", "a(sa(us))", [&](DBusMessageIter *value) {
            DBusMessageIter filters;
            bus.openContainer(value, 'a', "(sa(us))", &filters);
            const auto filter = [&](const char *name, const char *pattern) {
                DBusMessageIter filter, patterns, one;
                const std::uint32_t isGlob = 0;
                bus.openContainer(&filters, 'r', nullptr, &filter);
                bus.appendBasic(&filter, 's', &name);
                bus.openContainer(&filter, 'a', "(us)", &patterns);
                bus.openContainer(&patterns, 'r', nullptr, &one);
                bus.appendBasic(&one, 'u', &isGlob);
                bus.appendBasic(&one, 's', &pattern);
                bus.closeContainer(&patterns, &one);
                bus.closeContainer(&filter, &patterns);
                bus.closeContainer(&filters, &filter);
            };
            filter(FilterName, "*.mr");
            filter("All files", "*");
            bus.closeContainer(value, &filters);
        });
        bus.closeContainer(&arguments, &options);

        unsigned int serial = 0;
        bus.send(connection, call, &serial);
        bus.flush(connection);
        bus.unrefMessage(call);

        // The desktop may have to start its portal first.
        const auto patience = std::chrono::steady_clock::now() + std::chrono::seconds(20);
        std::string request;
        Outcome outcome = Outcome::Unavailable;
        for (bool isWaiting = true; isWaiting;) {
            const bool isConnected = bus.readWrite(connection, 100) != 0;
            while (DBusMessage *message = isWaiting ? bus.popMessage(connection) : nullptr) {
                DBusMessageIter it;
                const bool hasArguments = bus.initIter(message, &it) != 0;
                constexpr int Reply = 2, Error = 3;
                const int type = bus.getType(message);
                if ((type == Reply || type == Error) && bus.getReplySerial(message) == serial) {
                    if (type == Reply && hasArguments && bus.argType(&it) == 'o') {
                        const char *name = "";
                        bus.getBasic(&it, &name);
                        request = name;
                    }
                    else {
                        isWaiting = false;      // there is no portal, or it has no file dialog
                    }
                }
                else if (hasArguments && !request.empty() && bus.getPath(message) != nullptr && request == bus.getPath(message)
                    && bus.isSignal(message, "org.freedesktop.portal.Request", "Response") != 0
                    && bus.argType(&it) == 'u')
                {
                    // 0: picked, 1: cancelled, 2: ended some other way. Then, by name, "uris": the files.
                    std::uint32_t response = 2;
                    bus.getBasic(&it, &response);
                    outcome = Outcome::Cancelled;
                    isWaiting = false;
                    if (response == 0 && bus.next(&it) != 0 && bus.argType(&it) == 'a') {
                        DBusMessageIter entries;
                        bus.recurse(&it, &entries);
                        for (; bus.argType(&entries) == 'e'; bus.next(&entries)) {
                            DBusMessageIter entry, value, uris;
                            bus.recurse(&entries, &entry);
                            const char *name = "";
                            bus.getBasic(&entry, &name);
                            if (std::strcmp(name, "uris") != 0 || bus.next(&entry) == 0) continue;
                            bus.recurse(&entry, &value);
                            if (bus.argType(&value) != 'a') continue;
                            bus.recurse(&value, &uris);
                            if (bus.argType(&uris) != 's') continue;
                            const char *uri = "";
                            bus.getBasic(&uris, &uri);
                            *path = pathOf(uri);
                            if (!path->empty()) outcome = Outcome::Picked;
                        }
                    }
                }
                bus.unrefMessage(message);
            }
            if (!isConnected) isWaiting = false;
            if (isWaiting && request.empty() && std::chrono::steady_clock::now() > patience) isWaiting = false;
            if (isWaiting && stop) {
                // The dialog doesn't outlive the app.
                if (!request.empty()) {
                    DBusMessage *close = bus.newCall(Portal, request.c_str(), "org.freedesktop.portal.Request", "Close");
                    bus.send(connection, close, nullptr);
                    bus.flush(connection);
                    bus.unrefMessage(close);
                }
                outcome = Outcome::Cancelled;
                isWaiting = false;
            }
        }
        bus.closeConnection(connection);
        bus.unrefConnection(connection);
        return outcome;
    }

    // Runs a program that prints the file picked. Not through a shell, which would read what is in a folder's name.
    Outcome askProgram(std::vector<std::string> command, const std::atomic<bool> &stop, std::string *path) {
        int ends[2];
        if (pipe2(ends, O_CLOEXEC) != 0) return Outcome::Unavailable;
        std::vector<char *> arguments;
        for (std::string &argument : command) arguments.push_back(argument.data());
        arguments.push_back(nullptr);

        posix_spawn_file_actions_t actions;
        posix_spawn_file_actions_init(&actions);
        posix_spawn_file_actions_adddup2(&actions, ends[1], STDOUT_FILENO);
        pid_t child = 0;
        const int failure = posix_spawnp(&child, arguments[0], &actions, nullptr, arguments.data(), environ);
        posix_spawn_file_actions_destroy(&actions);
        ::close(ends[1]);
        if (failure != 0) {
            ::close(ends[0]);
            return Outcome::Unavailable;
        }

        std::string printed;
        for (bool isStopped = false;;) {
            if (stop && !isStopped) {
                kill(child, SIGTERM);
                isStopped = true;
            }
            pollfd waiting = { ends[0], POLLIN, 0 };
            const int ready = poll(&waiting, 1, 100);
            if (ready == 0 || (ready < 0 && errno == EINTR)) continue;
            char buffer[4096];
            const ssize_t length = (ready > 0) ? ::read(ends[0], buffer, sizeof(buffer)) : 0;
            if (length < 0 && errno == EINTR) continue;
            if (length <= 0) break;
            printed.append(buffer, static_cast<size_t>(length));
        }
        ::close(ends[0]);
        int status = 0;
        while (waitpid(child, &status, 0) < 0 && errno == EINTR) {}

        while (!printed.empty() && (printed.back() == '\n' || printed.back() == '\r')) printed.pop_back();
        if (stop) return Outcome::Cancelled;
        // 0: picked, 1: cancelled. Anything else: it couldn't open its window.
        if (!WIFEXITED(status) || WEXITSTATUS(status) > 1) return Outcome::Unavailable;
        if (WEXITSTATUS(status) != 0 || printed.empty()) return Outcome::Cancelled;
        *path = printed;
        return Outcome::Picked;
    }
}

void FileBrowser::open(const std::string &beside, unsigned long x11Window) {
    if (isOpen()) return;
    m_stop = m_done = false;
    m_path.clear();
    m_error.clear();
    m_thread = std::thread(&FileBrowser::run, this, beside, x11Window);
}

void FileBrowser::close() {
    if (!isOpen()) return;
    m_stop = true;
    m_thread.join();
}

bool FileBrowser::take(std::string *path, std::string *error) {
    if (!isOpen() || !m_done) return false;
    m_thread.join();
    *path = m_path;
    *error = m_error;
    return true;
}

void FileBrowser::run(const std::string &beside, unsigned long x11Window) {
    std::error_code failure;
    std::string start = std::filesystem::absolute(beside, failure).string();
    std::string folder = std::filesystem::path(start).parent_path().string();
    if (!std::filesystem::is_regular_file(start, failure) && !std::filesystem::is_directory(folder, failure)) {
        const char *home = std::getenv("HOME");
        folder = (home != nullptr) ? home : "/";
        start = folder + "/";
    }

    Outcome outcome = askPortal(folder, x11Window, m_stop, &m_path);
    std::vector<std::vector<std::string>> programs = {
        { "zenity", "--file-selection", std::string("--title=") + Title, "--filename=" + start,
            std::string("--file-filter=") + FilterName + " | *.mr", "--file-filter=All files | *" },
        { "kdialog", "--title", Title, "--getopenfilename", start, std::string(FilterName) + "\nAll files (*)" }
    };
    const char *desktop = std::getenv("XDG_CURRENT_DESKTOP");
    if (desktop != nullptr && std::strstr(desktop, "KDE") != nullptr) std::swap(programs[0], programs[1]);
    for (const auto &program : programs) {
        if (outcome == Outcome::Unavailable) outcome = askProgram(program, m_stop, &m_path);
    }
    if (outcome == Outcome::Unavailable) {
        m_error = "No file browser found: install zenity or kdialog";
    }
    m_done = true;
}
