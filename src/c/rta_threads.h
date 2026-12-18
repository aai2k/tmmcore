/* Private to rta.c. No global worker count or pointers into a previous call.
 * The caller works on range 0 and waits for every other range before returning. */
#ifndef TMM_RTA_THREADS_H
#define TMM_RTA_THREADS_H

typedef struct {
    rta_band band;
    int width, count;
} rta_work;

/* Cut only between full SIMD groups. A worker sees the same neighbours
 * and takes the same numerical fallbacks as the serial call. */
static void rta_range(const rta_work *work, int index) {
    rta_band band = work->band;
    int width = work->width, size = band.grid->nLam;
    int groups = size / width;
    int first = (int)((long long)groups * index / work->count) * width;
    int end = index + 1 == work->count ? size
        : (int)((long long)groups * (index + 1) / work->count) * width;
    if (band.layers) band.layers += (size_t)index * 3 * band.grid->N;
    for (int li = first; li < end; li += width) {
        while (width > end - li) width /= 2;
        grid_group(&band, li, width);
    }
}

#if defined(_WIN32) && !defined(__wasm__) && !defined(__EMSCRIPTEN__)
#include <windows.h>

typedef struct {
    const rta_work *work;
    volatile LONG next;
} rta_queue;

static int rta_workers(int requested, int groups) {
    SYSTEM_INFO info;
    GetSystemInfo(&info);
    int limit = requested < groups ? requested : groups;
    return (DWORD)limit < info.dwNumberOfProcessors ? limit : (int)info.dwNumberOfProcessors;
}

static VOID CALLBACK rta_callback(PTP_CALLBACK_INSTANCE instance, PVOID context, PTP_WORK item) {
    rta_queue *queue = (rta_queue *)context;
    (void)instance;
    (void)item;
    rta_range(queue->work, (int)InterlockedIncrement(&queue->next));
}

static void rta_dispatch(rta_work *work) {
    rta_queue queue = { work, 0 };
    PTP_WORK item = CreateThreadpoolWork(rta_callback, &queue, NULL);
    if (!item) {
        work->count = 1;
        rta_range(work, 0);
        return;
    }
    for (int i = 1; i < work->count; i++) SubmitThreadpoolWork(item);
    rta_range(work, 0);
    WaitForThreadpoolWorkCallbacks(item, FALSE);
    CloseThreadpoolWork(item);
}

#elif defined(TMM_USE_PTHREADS) && !defined(__wasm__) && !defined(__EMSCRIPTEN__)
#define TMM_RTA_PTHREADS
#include <pthread.h>
#include <unistd.h>

typedef struct {
    const rta_work *work;
    int index;
    pthread_t thread;
} rta_task;

static int rta_workers(int requested, int groups) {
    long cpus = sysconf(_SC_NPROCESSORS_ONLN);
    int limit = requested < groups ? requested : groups;
    return cpus > 0 && cpus < limit ? (int)cpus : limit;
}

static void *rta_callback(void *context) {
    const rta_task *task = (const rta_task *)context;
    rta_range(task->work, task->index);
    return NULL;
}

static void rta_dispatch(rta_work *work) {
    rta_task *tasks = (rta_task *)calloc((size_t)work->count, sizeof(rta_task));
    if (!tasks) {
        work->count = 1;
        rta_range(work, 0);
        return;
    }
    int next = 1;
    for (; next < work->count; next++) {
        tasks[next].work = work;
        tasks[next].index = next;
        if (pthread_create(&tasks[next].thread, NULL, rta_callback, &tasks[next])) break;
    }
    rta_range(work, 0);
    /* If the OS could not start a helper, finish its range here. */
    for (int i = next; i < work->count; i++) rta_range(work, i);
    for (int i = 1; i < next; i++) pthread_join(tasks[i].thread, NULL);
    free(tasks);
}

#else
/* Plain C99 and both WebAssembly builds have no threading dependency. */
static int rta_workers(int requested, int groups) {
    (void)requested;
    (void)groups;
    return 1;
}
static void rta_dispatch(rta_work *work) { rta_range(work, 0); }
#endif

/* pthread_join is a cancellation point. Keep the calling thread's frame
 * and its buffers alive until all helpers have stopped using them. */
static void rta_execute(rta_work *work) {
#ifdef TMM_RTA_PTHREADS
    int previous = PTHREAD_CANCEL_ENABLE;
    int parallel = work->count > 1;
    if (parallel) pthread_setcancelstate(PTHREAD_CANCEL_DISABLE, &previous);
#endif
    if (work->count > 1) rta_dispatch(work);
    else rta_range(work, 0);
    free(work->band.layers);
#ifdef TMM_RTA_PTHREADS
    if (parallel) pthread_setcancelstate(previous, NULL);
#endif
}
#endif
