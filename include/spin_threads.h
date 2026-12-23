#ifndef ATG_ENGINE_SIM_SPIN_THREADS_H
#define ATG_ENGINE_SIM_SPIN_THREADS_H

#include <atomic>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

// Threads that do the same work over and over, some ten thousand times a second, each time some microseconds
// long. They wait for it by spinning, so give them no more threads than there are free cores. When none has come
// for a few milliseconds, as between the frames of a window or while it shows a menu, they sleep until it does.
class SpinThreads {
    public:
        // `work` gets the number of the thread it runs on, from 0 (the caller's) to threads - 1.
        SpinThreads(int threads, std::function<void(int)> work);
        ~SpinThreads();
        SpinThreads(const SpinThreads &) = delete;
        SpinThreads &operator=(const SpinThreads &) = delete;

        // Does the work on every thread, the caller's among them, and returns when all have finished.
        void run();

        int threads() const { return static_cast<int>(m_workers.size()) + 1; }

        // Lets the other hardware thread of a core on while this one spins.
        static void pause() {
#if defined(__x86_64__) || defined(__i386__)
            __builtin_ia32_pause();
#endif
        }

    private:
        void wait(int thread);

        std::function<void(int)> m_work;
        alignas(64) std::atomic<unsigned> m_round{ 0 };
        alignas(64) std::atomic<int> m_finished{ 0 };
        std::atomic<bool> m_stop{ false };
        // The workers asleep, and what wakes them.
        alignas(64) std::atomic<int> m_sleepers{ 0 };
        std::mutex m_sleepLock;
        std::condition_variable m_wake;
        std::vector<std::thread> m_workers;
};

#endif /* ATG_ENGINE_SIM_SPIN_THREADS_H */
