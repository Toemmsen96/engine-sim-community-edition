#ifndef ATG_ENGINE_SIM_GAS_PIPE_GPU_H
#define ATG_ENGINE_SIM_GAS_PIPE_GPU_H

#include <vector>

class GasPipe;

// Steps many gas pipes at once on an NVIDIA GPU (CUDA), each as GasPipe::run() would, but in single
// precision: the pipes of hundreds of engines simulated side by side, one block of threads for each pipe.
// Single precision keeps a pipe's waves to well below a millipascal because the solver works with the
// pressure's difference from the outside air's, and with the energy above that of still air at the
// outside's pressure, instead of the whole of either.
//
// Once added, a pipe's gas lives on the GPU: its own arrays are left as they were until download().
// Without CUDA, available() is false and run() steps the pipes on the processor.
class GasPipeBatch {
    public:
        GasPipeBatch();
        ~GasPipeBatch();

        static bool available();

        // Adds pipes and copies their gas to the GPU. Returns the number of the first, in the order added.
        int add(const std::vector<GasPipe *> &pipes);
        int pipeCount() const { return static_cast<int>(m_pipes.size()); }

        // Steps every pipe added, each from what its prepare() set up, as its run() would; then each pipe's
        // finish() hands what crossed its ends to the volumes there. With `active`, one value for each pipe,
        // only those whose value isn't 0.
        void run(const std::vector<char> *active = nullptr) {
            launch(active);
            wait();
        }

        // run() in two halves: launch() sets the GPU going and returns, so that the processor can do other
        // work meanwhile; wait() waits for it and hands each pipe its results.
        void launch(const std::vector<char> *active = nullptr);
        void wait();

        // launch() and wait() in parts, so that threads can share the work around the GPU's: setInputs() for
        // ranges of pipes that together cover all, from any threads, then start(); sync(), then takeOutputs()
        // for each range, from any threads, before its volumes take what the pipes handed them.
        void setInputs(int first, int count, bool active);
        void start();
        void sync();
        void takeOutputs(int first, int count);

        // Copies the gas back from the GPU into the pipes' own arrays.
        void download();

    private:
        struct Device;
        Device *m_device = nullptr;
        std::vector<GasPipe *> m_pipes;
        bool m_launched = false;
        // Without CUDA: which pipes start() steps.
        std::vector<char> m_active;
};

#endif /* ATG_ENGINE_SIM_GAS_PIPE_GPU_H */
