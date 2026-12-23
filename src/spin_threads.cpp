#include "../include/spin_threads.h"

#include <chrono>
#include <utility>

namespace {
    // How long a worker spins and yields without work before it sleeps. Work comes every few microseconds while
    // an engine runs, so only a pause of the host's sends it to sleep.
    constexpr auto SleepAfter = std::chrono::milliseconds(5);
}

SpinThreads::SpinThreads(int threads, std::function<void(int)> work) : m_work(std::move(work)) {
    for (int t = 1; t < threads; ++t) m_workers.emplace_back([this, t] { wait(t); });
}

SpinThreads::~SpinThreads() {
    m_stop.store(true, std::memory_order_relaxed);
    m_round.fetch_add(1);
    {
        std::lock_guard<std::mutex> lock(m_sleepLock);
    }
    m_wake.notify_all();
    for (std::thread &w : m_workers) w.join();
}

void SpinThreads::run() {
    m_finished.store(0, std::memory_order_relaxed);
    // Sequentially consistent, as is a sleeper's count: either it sees the new round before it sleeps, or
    // this sees it asleep and wakes it.
    m_round.fetch_add(1);
    if (m_sleepers.load() > 0) {
        {
            std::lock_guard<std::mutex> lock(m_sleepLock);
        }
        m_wake.notify_all();
    }
    m_work(0);
    const int workers = static_cast<int>(m_workers.size());
    while (m_finished.load(std::memory_order_acquire) != workers) pause();
}

void SpinThreads::wait(int thread) {
    unsigned seen = 0;
    while (true) {
        unsigned round;
        int spins = 0;
        std::chrono::steady_clock::time_point since;
        while ((round = m_round.load(std::memory_order_acquire)) == seen) {
            if (++spins < 1 << 16) {
                pause();
                continue;
            }
            if (spins == 1 << 16) since = std::chrono::steady_clock::now();
            if (std::chrono::steady_clock::now() - since < SleepAfter) {
                std::this_thread::yield();
                continue;
            }
            m_sleepers.fetch_add(1);
            {
                std::unique_lock<std::mutex> lock(m_sleepLock);
                m_wake.wait(lock, [&] { return m_round.load() != seen; });
            }
            m_sleepers.fetch_sub(1);
        }
        seen = round;
        if (m_stop.load(std::memory_order_relaxed)) return;
        m_work(thread);
        m_finished.fetch_add(1, std::memory_order_release);
    }
}
