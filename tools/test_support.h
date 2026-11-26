/* What the standalone tests of 2026-11-18 share (test_readers.c, test_column.c, test_ros2.c,
 * test_config.c): the check counter, a temporary directory, text and file helpers, a way to keep
 * the model's printout out of the test's lines, and a way to run a call in a child process and
 * see how it ended. Everything is static: include it once, in the test's one source file.
 * (test_cloud.c and test_radiation.c, a day older, carry their own.) */
#ifndef SNAPE_TEST_SUPPORT_H
#define SNAPE_TEST_SUPPORT_H

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/wait.h>

#if defined(__GNUC__)
#define TS_UNUSED __attribute__((unused))
#else
#define TS_UNUSED
#endif

static int nfail = 0, ncheck = 0;
#define CHECK(cond, ...) do { ++ncheck; if (!(cond)) { ++nfail; if (nfail <= 40) { printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } } while (0)

TS_UNUSED static int close_rel(double a, double b, double rel) { return fabs(a - b) <= rel*fmax(fabs(a), fabs(b)); }

/* ========================================================================================
 * Text and files
 * ======================================================================================== */
typedef struct { char *s; size_t len, cap; } Buf;
TS_UNUSED static void buf_add(Buf *b, const char *fmt, ...)
{
    va_list ap;
    int n;
    for (;;) {
        va_start(ap, fmt);
        n = vsnprintf(b->s ? b->s + b->len : NULL, b->s ? b->cap - b->len : 0, fmt, ap);
        va_end(ap);
        if ( b->s != NULL && (size_t)n < b->cap - b->len ) { b->len += (size_t)n; return; }
        b->cap = (b->cap + (size_t)n + 64)*2;
        b->s = (char*)realloc(b->s, b->cap);
        if ( b->s == NULL ) { printf("FAIL: out of memory\n"); exit(1); }
    }
}

static char tmpdir[1024];
TS_UNUSED static const char *tmp(const char *name)     /* a path in the temporary directory (never freed: a case may keep it) */
{
    char path[1400];
    snprintf(path, sizeof(path), "%s/%s", tmpdir, name);
    return strdup(path);
}
TS_UNUSED static char *slurp(const char *path)
{
    FILE *fp = fopen(path, "rb");
    long n;
    char *s;
    if ( fp == NULL ) { printf("FAIL: cannot open %s\n", path); exit(1); }
    fseek(fp, 0, SEEK_END); n = ftell(fp); rewind(fp);
    s = (char*)malloc((size_t)n + 1);
    if ( fread(s, 1, (size_t)n, fp) != (size_t)n ) { printf("FAIL: cannot read %s\n", path); exit(1); }
    s[n] = '\0';
    fclose(fp);
    return s;
}
TS_UNUSED static void spit(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if ( fp == NULL ) { printf("FAIL: cannot write %s\n", path); exit(1); }
    fputs(text, fp);
    fclose(fp);
}
/* text with the first occurrence of find replaced */
TS_UNUSED static char *edit(const char *text, const char *find, const char *replace)
{
    const char *p = strstr(text, find);
    Buf b = {0};
    if ( p == NULL ) { printf("FAIL: the test's own text has no '%s'\n", find); exit(1); }
    buf_add(&b, "%.*s%s%s", (int)(p - text), text, replace, p + strlen(find));
    return b.s;
}
TS_UNUSED static char *append(const char *text, const char *more)
{
    Buf b = {0};
    buf_add(&b, "%s%s%s", text, ( text[0] != '\0' && text[strlen(text)-1] != '\n' ) ? "\n" : "", more);
    return b.s;
}
/* text without its last non-empty line */
TS_UNUSED static char *drop_last_line(const char *text)
{
    char *s = strdup(text);
    size_t n = strlen(s);
    while ( n > 0 && (s[n-1] == '\n' || s[n-1] == '\r') ) s[--n] = '\0';
    while ( n > 0 && s[n-1] != '\n' ) s[--n] = '\0';
    return s;
}
/* text without its last line that is neither blank nor a comment (the lines after it are kept) */
TS_UNUSED static char *drop_last_content_line(const char *text)
{
    const char *p = text, *last = NULL;
    size_t last_n = 0;
    Buf b = {0};
    while ( *p ) {
        const char *e = strchr(p, '\n');
        size_t n = e ? (size_t)(e - p) + 1 : strlen(p);
        char line[4096];
        snprintf(line, sizeof(line), "%.*s", (int)n, p);
        {
            const char *c = line;
            while ( *c == ' ' || *c == '\t' ) ++c;
            if ( !( *c == '\0' || *c == '\n' || *c == '\r' || *c == '#' ) ) { last = p; last_n = n; }
        }
        p += n;
    }
    if ( last == NULL ) { printf("FAIL: the test's own text has no content line\n"); exit(1); }
    buf_add(&b, "%.*s%s", (int)(last - text), text, last + last_n);
    return b.s;
}
/* text with the first line that holds nothing but `content` (and blanks) replaced by `line` */
TS_UNUSED static char *edit_line(const char *text, const char *content, const char *line)
{
    const char *p = text;
    Buf b = {0};
    while ( *p ) {
        const char *e = strchr(p, '\n'), *a = p, *z;
        size_t n = e ? (size_t)(e - p) : strlen(p);
        z = p + n;
        while ( a < z && (*a == ' ' || *a == '\t') ) ++a;
        while ( z > a && (z[-1] == ' ' || z[-1] == '\t' || z[-1] == '\r') ) --z;
        if ( (size_t)(z - a) == strlen(content) && strncmp(a, content, strlen(content)) == 0 ) {
            buf_add(&b, "%.*s%s%s", (int)(p - text), text, line, p + n);
            return b.s;
        }
        p += n + ( e ? 1 : 0 );
    }
    printf("FAIL: the test's own text has no line '%s'\n", content);
    exit(1);
}
/* a comment line and a blank line after every line of the text */
TS_UNUSED static char *with_comments(const char *text)
{
    Buf b = {0};
    const char *p = text;
    while ( *p ) {
        const char *e = strchr(p, '\n');
        size_t n = e ? (size_t)(e - p) : strlen(p);
        buf_add(&b, "%.*s\n# a comment line\n\n   \t# another, after blanks\n", (int)n, p);
        p += n + ( e ? 1 : 0 );
    }
    return b.s;
}

/* The model's readers print what they read; that belongs in a run's log, here it would bury the
 * test's lines. While quiet, stdout goes to a file, which is shown if the program ends there. */
static int  quiet_fd = -1;
static char quiet_path[1400];
TS_UNUSED static void quiet_begin(void)
{
    int fd;
    fflush(stdout);
    quiet_fd = dup(1);
    fd = open(quiet_path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    if ( fd < 0 || quiet_fd < 0 ) { fprintf(stderr, "FAIL: cannot redirect stdout\n"); exit(1); }
    dup2(fd, 1);
    close(fd);
}
TS_UNUSED static void quiet_end(void)
{
    fflush(stdout);
    dup2(quiet_fd, 1);
    close(quiet_fd);
    quiet_fd = -1;
}
TS_UNUSED static void quiet_atexit(void)
{
    if ( quiet_fd >= 0 ) {
        char *s;
        quiet_end();
        s = slurp(quiet_path);
        printf("FAIL: a reader ended the test on a file that should be sound; the end of what it printed:\n%s\n",
               strlen(s) > 600 ? s + strlen(s) - 600 : s);
        fflush(stdout);
    }
}

/* The temporary directory of a test, under $TMPDIR or /tmp; quiet output goes into it. */
TS_UNUSED static void make_tmpdir(const char *prefix)
{
    const char *base = getenv("TMPDIR");
    snprintf(tmpdir, sizeof(tmpdir), "%s/%s_XXXXXX", ( base != NULL && base[0] != '\0' ) ? base : "/tmp", prefix);
    if ( mkdtemp(tmpdir) == NULL ) { fprintf(stderr, "FAIL: cannot create a temporary directory %s\n", tmpdir); exit(2); }
    snprintf(quiet_path, sizeof(quiet_path), "%s/quiet.log", tmpdir);
    atexit(quiet_atexit);
}

/* ========================================================================================
 * A call in a child process
 * ======================================================================================== */
static char child_out[1 << 21];
TS_UNUSED static int run_child(void (*fn)(void))
{
    int fd[2], status;
    pid_t pid;
    size_t len = 0;
    ssize_t n;
    fflush(stdout); fflush(stderr);
    if ( pipe(fd) != 0 ) { perror("pipe"); exit(1); }
    pid = fork();
    if ( pid < 0 ) { perror("fork"); exit(1); }
    if ( pid == 0 ) {
        close(fd[0]);
        dup2(fd[1], 1); dup2(fd[1], 2);
        close(fd[1]);
        fn();
        fflush(stdout);
        _exit(0);
    }
    close(fd[1]);
    while ( len < sizeof(child_out) - 1 && (n = read(fd[0], child_out + len, sizeof(child_out) - 1 - len)) > 0 ) len += (size_t)n;
    child_out[len] = '\0';
    {   /* more than the buffer: keep the end, where a refusal is */
        char more[4096];
        while ( (n = read(fd[0], more, sizeof(more))) > 0 ) {
            memmove(child_out, child_out + n, sizeof(child_out) - 1 - (size_t)n);
            memcpy(child_out + sizeof(child_out) - 1 - (size_t)n, more, (size_t)n);
        }
    }
    close(fd[0]);
    waitpid(pid, &status, 0);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1000 - ( WIFSIGNALED(status) ? WTERMSIG(status) : 0 );
}
static int nrefused = 0, nsound = 0;
TS_UNUSED static const char *tail_of(const char *s) { size_t n = strlen(s); return n > 300 ? s + n - 300 : s; }
/* phrase != NULL: the call must end the child with EXIT_FAILURE, "FATAL" and the phrase;
 * phrase == NULL: the call must return. */
TS_UNUSED static void expect(void (*fn)(void), const char *what, const char *phrase)
{
    int rc = run_child(fn);
    if ( phrase != NULL ) {
        ++nrefused;
        CHECK(rc == EXIT_FAILURE && strstr(child_out, "FATAL") != NULL && strstr(child_out, phrase) != NULL,
              "%s: must be refused with '%s'; the child ended with %d and said: ...%s", what, phrase, rc, tail_of(child_out));
    } else {
        ++nsound;
        CHECK(rc == 0, "%s: must be read; the child ended with %d and said: ...%s", what, rc, tail_of(child_out));
    }
}
/* the same with *slot pointing at a temporary file holding text */
TS_UNUSED static void try_text(const char **slot, const char *text, void (*fn)(void), const char *what, const char *phrase)
{
    const char *keep = *slot, *path = tmp("case.txt");
    spit(path, text);
    *slot = path;
    expect(fn, what, phrase);
    *slot = keep;
}
/* the same with the file at path holding text for the time of the call */
TS_UNUSED static void try_file(const char *path, const char *text, void (*fn)(void), const char *what, const char *phrase)
{
    char *keep = slurp(path);
    spit(path, text);
    expect(fn, what, phrase);
    spit(path, keep);
    free(keep);
}

static unsigned ts_seed = 20261118u;
TS_UNUSED static double rnd(void) { ts_seed = ts_seed*1103515245u + 12345u; return ((ts_seed >> 8) & 0xffffff)/16777216.0; }

#endif /* SNAPE_TEST_SUPPORT_H */
