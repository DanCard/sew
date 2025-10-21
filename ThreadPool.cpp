#include "ThreadPool.h"

ThreadPool::ThreadPool(size_t num_threads)
{
    for (size_t i = 0; i < num_threads; ++i)
    {
        workers.emplace_back([this]()
                             {
            while (true)
            {
                std::function<void()> task;
                {
                    std::unique_lock<std::mutex> lock(this->queue_mutex);
                    this->condition.wait(lock, [this]() {
                        return this->stop.load() || !this->tasks.empty();
                    });

                    if (this->stop.load() && this->tasks.empty())
                    {
                        return;
                    }

                    if (!this->tasks.empty())
                    {
                        task = std::move(this->tasks.front());
                        this->tasks.pop();
                        this->active_tasks++;
                    }
                }

                if (task)
                {
                    task();

                    // Decrement active_tasks and notify while holding the lock
                    {
                        std::unique_lock<std::mutex> lock(this->queue_mutex);
                        this->active_tasks--;
                        this->finished_condition.notify_all();
                    }
                }
            } });
    }
}

ThreadPool::~ThreadPool()
{
    stop.store(true);
    condition.notify_all();
    for (std::thread &worker : workers)
    {
        if (worker.joinable())
        {
            worker.join();
        }
    }
}

void ThreadPool::enqueue(std::function<void()> task)
{
    {
        std::unique_lock<std::mutex> lock(queue_mutex);
        tasks.push(std::move(task));
    }
    condition.notify_one();
}

void ThreadPool::wait()
{
    std::unique_lock<std::mutex> lock(queue_mutex);
    finished_condition.wait(lock, [this]()
                            { return tasks.empty() && active_tasks.load() == 0; });
}
