#pragma once

#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <utility>

class Worker {
   private:
    std::thread worker_thread;
    std::mutex mtx;
    std::condition_variable cv_main;
    std::condition_variable cv_worker;

    bool terminate = false;
    bool work_ready = false;
    bool work_done = true;

    std::function<void()> current_task;
    std::exception_ptr task_exception = nullptr;

   public:
    Worker() {
        worker_thread = std::thread([this]() {
            while (true) {
                std::unique_lock<std::mutex> lock(mtx);
                cv_worker.wait(lock,
                               [this]() { return work_ready || terminate; });

                if (terminate) break;

                auto task = std::move(current_task);
                lock.unlock();

                std::exception_ptr err = nullptr;
                if (task) {
                    try {
                        task();
                    } catch (...) {
                        err = std::current_exception();
                    }
                }

                lock.lock();
                task_exception = err;
                work_ready = false;
                work_done = true;
                lock.unlock();
                cv_main.notify_one();
            }
        });
    }

    ~Worker() {
        {
            std::lock_guard<std::mutex> lock(mtx);
            terminate = true;
        }
        cv_worker.notify_one();
        if (worker_thread.joinable()) {
            worker_thread.join();
        }
    }

    Worker(const Worker&) = delete;
    Worker& operator=(const Worker&) = delete;

    template <typename F>
    void launch(F&& task) {
        std::unique_lock<std::mutex> lock(mtx);
        cv_main.wait(lock, [this]() { return work_done; });
        current_task = std::forward<F>(task);
        task_exception = nullptr;
        work_ready = true;
        work_done = false;
        lock.unlock();
        cv_worker.notify_one();
    }

    void wait() {
        std::unique_lock<std::mutex> lock(mtx);
        cv_main.wait(lock, [this]() { return work_done; });
        if (task_exception) {
            std::exception_ptr err = task_exception;
            task_exception = nullptr;
            std::rethrow_exception(err);
        }
    }
};
