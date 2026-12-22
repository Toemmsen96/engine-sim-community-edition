#include "../include/pipe_threads.h"

#include "../include/gas_pipe.h"

#include <algorithm>
#include <chrono>
#include <numeric>

namespace {
    void pause() {
#if defined(__x86_64__) || defined(__i386__)
        __builtin_ia32_pause();
#endif
    }

    // Pieces are cut at multiples of this many cells from the start of their pipe, and none is shorter unless
    // its pipe is. The walls of a range of cells are worked out four cells at a time and those left over one by
    // one, which differ in the last bit (GasPipe::walls): cut anywhere else, a cell would change from one way
    // to the other, and the sound with it.
    constexpr int Cut = 8;

    // How long a worker spins and yields without work before it sleeps. Work comes every 12.5 us while an
    // engine runs, so only a pause of the host's sends it to sleep.
    constexpr auto SleepAfter = std::chrono::milliseconds(5);
}

PipeThreads::PipeThreads(const std::vector<GasPipe *> &pipes, int threads) : m_pipes(pipes), m_requested(threads) {
    int total = 0;
    for (GasPipe *pipe : m_pipes) total += pipe->cellCount();
    m_threads = std::max(1, std::min(threads, total / Cut));
    m_stages.assign(m_pipes.size(), 0);
    m_threadPieces.resize(m_threads);

    // The cells in one row, longest pipe first, cut where each thread's share ends. Timing the pieces and
    // cutting again by what they cost made it no faster.
    std::vector<int> order(m_pipes.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return m_pipes[a]->cellCount() > m_pipes[b]->cellCount(); });
    int thread = 0, taken = 0;
    for (int index : order) {
        GasPipe *pipe = m_pipes[index];
        const int n = pipe->cellCount();
        int from = 0;
        while (from < n) {
            const bool last = thread == m_threads - 1;
            const int end = static_cast<int>(static_cast<long long>(total) * (thread + 1) / m_threads);
            int to = n;
            if (!last) {
                to = std::min((from + std::max(end - taken, 0) + Cut / 2) / Cut * Cut, n);
                if (n - to < Cut) to = n;
            }
            if (to > from) {
                Piece piece;
                piece.pipe = pipe;
                piece.index = index;
                piece.from = from;
                piece.to = to;
                const int at = static_cast<int>(m_pieces.size());
                if (from > 0) {
                    piece.before = at - 1;
                    m_pieces[at - 1].after = at;
                }
                m_pieces.push_back(piece);
                m_threadPieces[thread].push_back(at);
                taken += to - from;
            }
            // The next piece of a pipe always goes to the next thread.
            if (!last && (to < n || taken >= end - Cut / 2)) ++thread;
            from = to;
        }
    }
    m_progress = std::make_unique<Progress[]>(m_pieces.size());

    for (int t = 1; t < m_threads; ++t) m_workers.emplace_back([this, t] { work(t); });
}

PipeThreads::~PipeThreads() {
    m_stop.store(true, std::memory_order_relaxed);
    m_round.fetch_add(1);
    {
        std::lock_guard<std::mutex> lock(m_sleepLock);
    }
    m_wake.notify_all();
    for (std::thread &w : m_workers) w.join();
}

void PipeThreads::run() {
    for (size_t i = 0; i < m_pipes.size(); ++i) {
        m_pipes[i]->beginRun();
        m_stages[i] = 4 * m_pipes[i]->substeps();
    }
    for (size_t i = 0; i < m_pieces.size(); ++i) {
        m_progress[i].done.store(0, std::memory_order_relaxed);
        m_progress[i].fastest = -1;
    }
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
    runPieces(0);
    while (m_finished.load(std::memory_order_acquire) != m_threads - 1) pause();

    std::vector<double> fastest(m_pipes.size(), -1.0);
    for (size_t i = 0; i < m_pieces.size(); ++i) {
        double &f = fastest[m_pieces[i].index];
        f = std::max(f, m_progress[i].fastest);
    }
    for (size_t i = 0; i < m_pipes.size(); ++i) m_pipes[i]->endRun(fastest[i]);
}

void PipeThreads::work(int thread) {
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
        runPieces(thread);
        m_finished.fetch_add(1, std::memory_order_release);
    }
}

// Takes the thread's pieces through their stages, one stage of each in turn, as far as their neighbours let
// them: a piece whose neighbour is on another thread would otherwise wait while this thread does all the stages
// of its other pieces, and that neighbour with it.
void PipeThreads::runPieces(int thread) {
    const std::vector<int> &mine = m_threadPieces[thread];
    int left = static_cast<int>(mine.size());
    while (left > 0) {
        bool moved = false;
        for (int i : mine) {
            const Piece &piece = m_pieces[i];
            Progress &progress = m_progress[i];
            const int stages = m_stages[piece.index];
            const int done = progress.done.load(std::memory_order_relaxed);
            if (done == stages) continue;
            if (piece.before >= 0 && m_progress[piece.before].done.load(std::memory_order_acquire) < done) continue;
            if (piece.after >= 0 && m_progress[piece.after].done.load(std::memory_order_acquire) < done) continue;
            const int k = done % 4;
            piece.pipe->stage(k, piece.from, piece.to);
            if (k == 3) {
                const double v = piece.pipe->endSubstep(done / 4, piece.from, piece.to);
                if (v >= 0) progress.fastest = v;
            }
            progress.done.store(done + 1, std::memory_order_release);
            moved = true;
            if (done + 1 == stages) --left;
        }
        if (!moved) pause();
    }
}
