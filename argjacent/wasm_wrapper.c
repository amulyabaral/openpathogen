/* WASM wrapper for ARGjacent (aw + awx + awv) — exposes entry points to JavaScript */

#define _POSIX_C_SOURCE 200809L
#include <emscripten.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int aw_main(int argc, char **argv);
int aw_dump_anchors_file(int k, int w, const char *in_fa, const char *out_tsv);
int awx_main(int argc, char **argv);
int awv_main(int argc, char **argv);

static char **create_argv_from_string(const char *prog, const char *args_string, int *argc_out) {
    int argc = 1;
    const char *p = args_string ? args_string : "";
    int in_arg = 0;

    while (*p) {
        if (*p == ' ' || *p == '\t') {
            in_arg = 0;
        } else if (!in_arg) {
            argc++;
            in_arg = 1;
        }
        p++;
    }

    char **argv = (char **)malloc((size_t)(argc + 1) * sizeof(char *));
    argv[0] = strdup(prog);

    argc = 1;
    p = args_string ? args_string : "";
    in_arg = 0;
    const char *arg_start = p;

    while (*p) {
        if (*p == ' ' || *p == '\t') {
            if (in_arg) {
                size_t len = (size_t)(p - arg_start);
                argv[argc] = (char *)malloc(len + 1);
                memcpy(argv[argc], arg_start, len);
                argv[argc][len] = '\0';
                argc++;
                in_arg = 0;
            }
        } else if (!in_arg) {
            arg_start = p;
            in_arg = 1;
        }
        p++;
    }

    if (in_arg) {
        size_t len = (size_t)(p - arg_start);
        argv[argc] = (char *)malloc(len + 1);
        memcpy(argv[argc], arg_start, len);
        argv[argc][len] = '\0';
        argc++;
    }

    argv[argc] = NULL;
    *argc_out = argc;
    return argv;
}

static void free_argv(char **argv) {
    if (!argv) return;
    for (int i = 0; argv[i]; i++) free(argv[i]);
    free(argv);
}

EMSCRIPTEN_KEEPALIVE
int argjacent_aw_run(const char *args_string) {
    int argc = 0;
    char **argv = create_argv_from_string("aw", args_string, &argc);
    int rc = aw_main(argc, argv);
    fflush(stdout);
    fflush(stderr);
    free_argv(argv);
    return rc;
}

EMSCRIPTEN_KEEPALIVE
int argjacent_aw_anchors(int k, int w, const char *in_fa, const char *out_tsv) {
    int rc = aw_dump_anchors_file(k, w, in_fa, out_tsv);
    fflush(stdout);
    fflush(stderr);
    return rc;
}

EMSCRIPTEN_KEEPALIVE
int argjacent_awx_run(const char *args_string) {
    int argc = 0;
    char **argv = create_argv_from_string("awx", args_string, &argc);
    int rc = awx_main(argc, argv);
    fflush(stdout);
    fflush(stderr);
    free_argv(argv);
    return rc;
}

EMSCRIPTEN_KEEPALIVE
int argjacent_awv_run(const char *args_string) {
    int argc = 0;
    char **argv = create_argv_from_string("awv", args_string, &argc);
    int rc = awv_main(argc, argv);
    fflush(stdout);
    fflush(stderr);
    free_argv(argv);
    return rc;
}

EMSCRIPTEN_KEEPALIVE
const char *argjacent_get_version(void) {
    return "0.6.0";
}
