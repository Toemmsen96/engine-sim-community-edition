#ifndef ATG_ENGINE_SIM_PIPE_THREADS_H
#define ATG_ENGINE_SIM_PIPE_THREADS_H

#include <atomic>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

class GasPipe;

// Steps the gas pipes of one simulation on several threads, as GasPipe::run() of each would. The cells of all
// the pipes, longest pipe first, are cut into one stretch per thread: a thread may take a piece of the
// tailpipe, or several short runners. Each piece of a pipe starts a stage of its steps once the pieces beside
// it have finished the stage before (GasPipe::stage), so threads wait only for their neighbours, not for all.
// The sound comes out the same, to the bit, as with GasPipe::run().
//
// The other threads wait for work by spinning: it comes eighty thousand times a second, each time some
// microseconds long. So give it no more threads than there are free cores. When none has come for a few
// milliseconds, as between the frames of a window or while it shows a menu, they sleep until it does.
class PipeThreads {
    public:
        PipeThreads(const std::vector<GasPipe *> &pipes, int threads);
        ~PipeThreads();

        // Steps every pipe, on the caller's thread and the others, after each was prepared (GasPipe::prepare).
        void run();

        // The threads asked for, and those it runs on: no more than the pipes have pieces worth sharing.
        int requested() const { return m_requested; }
        int threads() const { return m_threads; }

    private:
        // A stretch of cells of one pipe.
        struct Piece {
            GasPipe *pipe = nullptr;
            int index = 0;
            int from = 0, to = 0;
            // The pieces before and after it in the pipe, or -1.
            int before = -1, after = -1;
        };

        // What a piece has done in this run, on a cache line of its own: the threads beside it read it.
        struct alignas(64) Progress {
            // The stages finished, counted over the run's steps (four to a step).
            std::atomic<int> done{ 0 };
            // The fastest wave its cells had when the walls acted, or -1.
            double fastest = -1;
        };

        void work(int thread);
        void runPieces(int thread);

        std::vector<GasPipe *> m_pipes;
        std::vector<Piece> m_pieces;
        std::unique_ptr<Progress[]> m_progress;
        // The stages of each pipe in this run.
        std::vector<int> m_stages;
        // The pieces of each thread.
        std::vector<std::vector<int>> m_threadPieces;

        int m_requested = 1, m_threads = 1;
        std::vector<std::thread> m_workers;
        alignas(64) std::atomic<unsigned> m_round{ 0 };
        alignas(64) std::atomic<int> m_finished{ 0 };
        std::atomic<bool> m_stop{ false };
        // The workers asleep, and what wakes them.
        alignas(64) std::atomic<int> m_sleepers{ 0 };
        std::mutex m_sleepLock;
        std::condition_variable m_wake;
};

#endif /* ATG_ENGINE_SIM_PIPE_THREADS_H */
