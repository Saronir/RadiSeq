// Linux/x86-64 flat PC sampling for an untimed, separately launched RadiSeq.
// No symbol resolution, locking or I/O in the signal handler.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>
#include <ucontext.h>

enum { capacity=262144 };
static uintptr_t samples[capacity];
static unsigned count;
_Static_assert(__atomic_always_lock_free(sizeof(unsigned),0), "lock-free counter required");

static void sample(int sig, siginfo_t *info, void *ctx) {
    const unsigned i=__atomic_fetch_add(&count,1,__ATOMIC_RELAXED);
    if (i<capacity) samples[i]=((ucontext_t*)ctx)->uc_mcontext.gregs[REG_RIP];
}

__attribute__((constructor)) static void start(void) {
    struct sigaction action={.sa_flags=SA_RESTART|SA_SIGINFO,.sa_sigaction=sample};
    sigemptyset(&action.sa_mask);
    struct itimerval timer={{0,1000},{0,1000}};
    if (sigaction(SIGPROF,&action,NULL) || setitimer(ITIMER_PROF,&timer,NULL)) abort();
}

__attribute__((destructor)) static void finish(void) {
    struct itimerval stop={0};
    setitimer(ITIMER_PROF,&stop,NULL);
    const char *path=getenv("RADISEQ_PC_FILE");
    if (!path || count>=capacity) return;
    FILE *out=fopen(path,"wx");
    if (!out) return;
    for (unsigned i=0;i<count;++i) {
        Dl_info info={0};
        dladdr((void*)samples[i],&info);
        fprintf(out,"%lx\t%s\t%s\n",(unsigned long)(samples[i]-(uintptr_t)info.dli_fbase),
                info.dli_fname?info.dli_fname:"?",info.dli_sname?info.dli_sname:"?");
    }
    fclose(out);
}
