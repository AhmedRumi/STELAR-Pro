/*
 * prepare_gdl_input_fast: multi-threaded drop-in for scripts/prepare_gdl_input.py.
 *
 * Same command line (--input --reference --output --metadata [--expected-genes N]) plus
 * [--threads N]. On success it writes the same bytes as the Python script: the
 * species-labelled gene trees (one per line) and the metadata JSON (same keys, order,
 * SHA-256 values and formatting), and prints the same summary line.
 *
 * Input that is not pure ASCII is not handled here (Python decodes it as text and its
 * whitespace and string rules then differ from bytes): exit code 3, run the Python script.
 * Errors: message "GDL input preparation failed: ..." on stderr and exit code 2, as Python.
 *
 * Pipeline: the input is mapped; one thread hashes it (raw SHA-256); trees are split at
 * ';' (optimistic, checked) and relabelled by worker threads in parallel; one thread writes
 * the relabelled trees in input order and hashes them (normalized SHA-256). If a tree
 * contains a quote or a '[' comment, the ';' split may be wrong, so everything is redone
 * with the exact sequential splitter of the Python script.
 *
 * Speed (1000 SimPhy gene families, dup 1 / loss 1): 100,000 species (4.2 GB) in about 40 s
 * on 8 threads against about 15 min for the Python script; 250,000 species (11.7 GB) in
 * 13 s on 30 threads (Ryzen 9 7950X). The two SHA-256 digests use the SHA extensions of
 * the CPU when present (runtime check; PREP_FAST_NO_SHANI=1 forces the portable code).
 *
 * Build: scripts/build_prepare_gdl_input_fast.sh  (-> scripts/bin/prepare_gdl_input_fast)
 * Tests: python3 test/test_prepare_gdl_input_fast.py  (byte comparison with the Python script)
 */
#define _GNU_SOURCE
#include <cpuid.h>
#include <errno.h>
#include <fcntl.h>
#include <immintrin.h>
#include <limits.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

/* ------------------------------------------------------------------ errors */

static void fail(const char *fmt, ...) {
    va_list ap;
    fputs("GDL input preparation failed: ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    exit(2);
}

static void unsupported(const char *what) {
    fprintf(stderr, "prepare_gdl_input_fast: %s; use scripts/prepare_gdl_input.py\n", what);
    exit(3);
}

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) fail("out of memory (%zu bytes)", n);
    return p;
}

/* Python str.isspace() for ASCII */
static inline int pyspace(unsigned char c) {
    return c == ' ' || (c >= 9 && c <= 13) || (c >= 28 && c <= 31);
}

/* ------------------------------------------------------------------ SHA-256 */

static const uint32_t K256[64] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};

#define ROR(x, n) (((x) >> (n)) | ((x) << (32 - (n))))
static void sha256_blocks_portable(uint32_t st[8], const uint8_t *p, size_t nb) {
    while (nb--) {
        uint32_t w[64];
        for (int i = 0; i < 16; i++)
            w[i] = (uint32_t)p[4 * i] << 24 | (uint32_t)p[4 * i + 1] << 16 | (uint32_t)p[4 * i + 2] << 8 | p[4 * i + 3];
        for (int i = 16; i < 64; i++) {
            uint32_t s0 = ROR(w[i - 15], 7) ^ ROR(w[i - 15], 18) ^ (w[i - 15] >> 3);
            uint32_t s1 = ROR(w[i - 2], 17) ^ ROR(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = st[0], b = st[1], c = st[2], d = st[3], e = st[4], f = st[5], g = st[6], h = st[7];
        for (int i = 0; i < 64; i++) {
            uint32_t t1 = h + (ROR(e, 6) ^ ROR(e, 11) ^ ROR(e, 25)) + ((e & f) ^ (~e & g)) + K256[i] + w[i];
            uint32_t t2 = (ROR(a, 2) ^ ROR(a, 13) ^ ROR(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
            h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        st[0] += a; st[1] += b; st[2] += c; st[3] += d; st[4] += e; st[5] += f; st[6] += g; st[7] += h;
        p += 64;
    }
}

__attribute__((target("sha,sse4.1,ssse3")))
static void sha256_blocks_ni(uint32_t st[8], const uint8_t *p, size_t nb) {
    const __m128i MASK = _mm_set_epi64x(0x0c0d0e0f08090a0bULL, 0x0405060700010203ULL);
    __m128i tmp = _mm_loadu_si128((const __m128i *)&st[0]);
    __m128i s1 = _mm_loadu_si128((const __m128i *)&st[4]);
    tmp = _mm_shuffle_epi32(tmp, 0xB1);        /* CDAB */
    s1 = _mm_shuffle_epi32(s1, 0x1B);          /* EFGH */
    __m128i s0 = _mm_alignr_epi8(tmp, s1, 8);  /* ABEF */
    s1 = _mm_blend_epi16(s1, tmp, 0xF0);       /* CDGH */
    while (nb--) {
        __m128i a0 = s0, c0 = s1, w[16];
        for (int i = 0; i < 4; i++)
            w[i] = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *)(p + 16 * i)), MASK);
        for (int i = 4; i < 16; i++)
            w[i] = _mm_sha256msg2_epu32(
                _mm_add_epi32(_mm_sha256msg1_epu32(w[i - 4], w[i - 3]), _mm_alignr_epi8(w[i - 1], w[i - 2], 4)),
                w[i - 1]);
        for (int i = 0; i < 16; i++) {
            __m128i m = _mm_add_epi32(w[i], _mm_loadu_si128((const __m128i *)&K256[4 * i]));
            s1 = _mm_sha256rnds2_epu32(s1, s0, m);
            m = _mm_shuffle_epi32(m, 0x0E);
            s0 = _mm_sha256rnds2_epu32(s0, s1, m);
        }
        s0 = _mm_add_epi32(s0, a0);
        s1 = _mm_add_epi32(s1, c0);
        p += 64;
    }
    tmp = _mm_shuffle_epi32(s0, 0x1B);         /* FEBA */
    s1 = _mm_shuffle_epi32(s1, 0xB1);          /* DCHG */
    s0 = _mm_blend_epi16(tmp, s1, 0xF0);       /* DCBA */
    s1 = _mm_alignr_epi8(s1, tmp, 8);          /* ABEF -> HGFE */
    _mm_storeu_si128((__m128i *)&st[0], s0);
    _mm_storeu_si128((__m128i *)&st[4], s1);
}

static void (*sha256_blocks)(uint32_t *, const uint8_t *, size_t) = sha256_blocks_portable;

static void sha256_select(void) {
    unsigned a, b, c, d;
    if (getenv("PREP_FAST_NO_SHANI")) return;
    if (__get_cpuid_count(7, 0, &a, &b, &c, &d) && (b & (1u << 29)) && __get_cpuid(1, &a, &b, &c, &d) &&
        (c & (1u << 19)) && (c & (1u << 9)))
        sha256_blocks = sha256_blocks_ni;
}

typedef struct {
    uint32_t st[8];
    uint64_t len;
    uint8_t buf[64];
    size_t nbuf;
} sha256_ctx;

static void sha256_init(sha256_ctx *c) {
    static const uint32_t iv[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                   0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    memcpy(c->st, iv, sizeof iv);
    c->len = 0;
    c->nbuf = 0;
}

static void sha256_update(sha256_ctx *c, const void *data, size_t n) {
    const uint8_t *p = data;
    c->len += n;
    if (c->nbuf) {
        size_t k = 64 - c->nbuf < n ? 64 - c->nbuf : n;
        memcpy(c->buf + c->nbuf, p, k);
        c->nbuf += k; p += k; n -= k;
        if (c->nbuf == 64) { sha256_blocks(c->st, c->buf, 1); c->nbuf = 0; }
    }
    if (n >= 64) { sha256_blocks(c->st, p, n / 64); p += n / 64 * 64; n %= 64; }
    if (n) { memcpy(c->buf, p, n); c->nbuf = n; }
}

static void sha256_hex(sha256_ctx *c, char out[65]) {
    uint64_t bits = c->len * 8;
    uint8_t pad[72] = {0x80};
    size_t padn = (c->nbuf < 56 ? 56 : 120) - c->nbuf;
    sha256_update(c, pad, padn);
    uint8_t lb[8];
    for (int i = 0; i < 8; i++) lb[i] = (uint8_t)(bits >> (56 - 8 * i));
    sha256_update(c, lb, 8);
    for (int i = 0; i < 8; i++) sprintf(out + 8 * i, "%08x", c->st[i]);
    out[64] = 0;
}

/* ------------------------------------------------------------------ files */

typedef struct { const uint8_t *p; size_t n; int mapped; } blob;

static blob read_blob(const char *path) {
    blob b = {0};
    int fd = open(path, O_RDONLY);
    if (fd < 0) fail("[Errno %d] %s: '%s'", errno, strerror(errno), path);
    struct stat sb;
    if (fstat(fd, &sb) < 0) fail("[Errno %d] %s: '%s'", errno, strerror(errno), path);
    if (S_ISDIR(sb.st_mode)) fail("[Errno 21] Is a directory: '%s'", path);
    b.n = (size_t)sb.st_size;
    if (b.n) {
        void *m = mmap(NULL, b.n, PROT_READ, MAP_PRIVATE, fd, 0);
        if (m == MAP_FAILED) fail("cannot map '%s': %s", path, strerror(errno));
        madvise(m, b.n, MADV_WILLNEED);
        b.p = m;
        b.mapped = 1;
    } else {
        b.p = (const uint8_t *)"";
    }
    close(fd);
    return b;
}

/* Path.resolve() (non-strict): realpath of the longest existing prefix + the rest */
static char *resolve_path(const char *path) {
    char *abs;
    if (path[0] == '/') abs = strdup(path);
    else {
        char cwd[PATH_MAX];
        if (!getcwd(cwd, sizeof cwd)) fail("getcwd failed");
        abs = xmalloc(strlen(cwd) + strlen(path) + 2);
        sprintf(abs, "%s/%s", cwd, path);
    }
    char *r = realpath(abs, NULL);
    if (r) { free(abs); return r; }
    /* non-existing: resolve the parent, append the last component */
    char *slash = strrchr(abs, '/');
    if (!slash || slash == abs) return abs;
    *slash = 0;
    char *parent = resolve_path(abs);
    char *out = xmalloc(strlen(parent) + strlen(slash + 1) + 2);
    sprintf(out, "%s/%s", strcmp(parent, "/") ? parent : "", slash + 1);
    free(parent);
    free(abs);
    return out;
}

/* ------------------------------------------------------------------ reference taxa */

typedef struct { const char *s; uint32_t len; } str;

static int ntaxa;
static str *taxa;              /* taxa[i] = label of species i (owned) */
/* lookup: canonical decimal labels through an array, the rest through a hash table */
static int32_t *num_index;     /* num_index[v] = species id + 1 */
static uint64_t num_cap;
static uint32_t hcap;
static int32_t *htab;          /* open addressing, species id + 1 */

static uint64_t hash_bytes(const char *s, size_t n) {
    uint64_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < n; i++) { h ^= (uint8_t)s[i]; h *= 1099511628211ULL; }
    return h ^ (h >> 29);
}

static int canonical_decimal(const char *s, size_t n, uint64_t *v) {
    if (n == 0 || n > 18) return 0;
    if (n > 1 && s[0] == '0') return 0;
    uint64_t x = 0;
    for (size_t i = 0; i < n; i++) {
        if (s[i] < '0' || s[i] > '9') return 0;
        x = x * 10 + (uint64_t)(s[i] - '0');
    }
    *v = x;
    return 1;
}

/* species id of label s[0..n) or -1 */
static inline int taxon_id(const char *s, size_t n) {
    uint64_t v;
    if (canonical_decimal(s, n, &v) && v < num_cap) {
        int32_t id = num_index[v];
        if (id) return id - 1;
    }
    if (!hcap) return -1;
    uint64_t h = hash_bytes(s, n);
    for (uint32_t i = (uint32_t)h & (hcap - 1);; i = (i + 1) & (hcap - 1)) {
        int32_t id = htab[i];
        if (!id) return -1;
        if (taxa[id - 1].len == n && memcmp(taxa[id - 1].s, s, n) == 0) return id - 1;
    }
}

/* NewickParser of calculate_rf_rate.py, iteratively */
typedef struct { const char *t; size_t n, pos; } parser;

static void perr(parser *p, const char *msg) {
    fail("%s at character %zu", msg, p->pos + 1);
}
static void p_comment(parser *p) {
    int depth = 0;
    while (p->pos < p->n) {
        char c = p->t[p->pos++];
        if (c == '[') depth++;
        else if (c == ']') { depth--; if (depth == 0) return; }
    }
    perr(p, "unterminated Newick comment");
}
static void p_skip(parser *p) {
    while (p->pos < p->n) {
        if (pyspace((unsigned char)p->t[p->pos])) p->pos++;
        else if (p->t[p->pos] == '[') p_comment(p);
        else break;
    }
}
static int p_peek(parser *p) { return p->pos < p->n ? (unsigned char)p->t[p->pos] : -1; }

/* returns 1 and the label (malloc'd) or 0 for no label */
static int p_label(parser *p, int required, char **out, size_t *outn) {
    p_skip(p);
    int c = p_peek(p);
    if (c < 0 || strchr("(),:;", c)) {
        if (required) perr(p, "expected a leaf label");
        return 0;
    }
    if (c == '\'') {
        p->pos++;
        char *buf = xmalloc(p->n - p->pos + 1);
        size_t k = 0;
        while (p->pos < p->n) {
            char ch = p->t[p->pos++];
            if (ch == '\'') {
                if (p_peek(p) == '\'') { buf[k++] = '\''; p->pos++; continue; }
                buf[k] = 0; *out = buf; *outn = k;
                return 1;
            }
            buf[k++] = ch;
        }
        perr(p, "unterminated quoted label");
    }
    size_t start = p->pos;
    while (p->pos < p->n) {
        char ch = p->t[p->pos];
        if (pyspace((unsigned char)ch) || strchr("(),:;[]", ch)) break;
        p->pos++;
    }
    if (p->pos == start) {
        if (required) perr(p, "expected a leaf label");
        return 0;
    }
    char *buf = xmalloc(p->pos - start + 1);
    memcpy(buf, p->t + start, p->pos - start);
    buf[p->pos - start] = 0;
    *out = buf; *outn = p->pos - start;
    return 1;
}
static void p_branch(parser *p) {
    p_skip(p);
    if (p_peek(p) != ':') return;
    p->pos++;
    size_t start = p->pos;
    while (p->pos < p->n) {
        char c = p->t[p->pos];
        if (c == ',' || c == ')' || c == ';') break;
        if (c == '[') p_comment(p);
        else p->pos++;
    }
    int blank = 1;
    for (size_t i = start; i < p->pos; i++) if (!pyspace((unsigned char)p->t[i])) { blank = 0; break; }
    if (blank) perr(p, "branch length is empty");
}

static int cmp_str(const void *a, const void *b) {
    const str *x = a, *y = b;
    size_t n = x->len < y->len ? x->len : y->len;
    int c = memcmp(x->s, y->s, n);
    return c ? c : (x->len > y->len) - (x->len < y->len);
}

static void load_reference(const uint8_t *data, size_t n) {
    for (size_t i = 0; i < n; i++) if (data[i] & 0x80) unsupported("reference tree is not ASCII");
    size_t a = 0, b = n;
    while (a < b && pyspace(data[a])) a++;
    while (b > a && pyspace(data[b - 1])) b--;
    parser P = {(const char *)data + a, b - a, 0}, *p = &P;
    size_t cap = 1024, *stack = xmalloc(cap * sizeof *stack), depth = 0;
    size_t lcap = 1024;
    taxa = xmalloc(lcap * sizeof *taxa);
    ntaxa = 0;
    p_skip(p);
    if (p->pos >= p->n) fail("tree is empty");
    for (;;) {
        /* start of a subtree */
        p_skip(p);
        if (p_peek(p) == '(') {
            p->pos++;
            if (depth == cap) { cap *= 2; stack = realloc(stack, cap * sizeof *stack); }
            stack[depth++] = 0;
            continue;
        }
        char *lab; size_t ln;
        p_label(p, 1, &lab, &ln);
        if (ntaxa == (int)lcap) { lcap *= 2; taxa = realloc(taxa, lcap * sizeof *taxa); }
        taxa[ntaxa].s = lab; taxa[ntaxa].len = (uint32_t)ln; ntaxa++;
        p_branch(p);
        /* after a subtree */
        for (;;) {
            if (!depth) goto done;
            stack[depth - 1]++;
            p_skip(p);
            int t = p_peek(p);
            if (t == ',') { p->pos++; break; }
            if (t == ')') {
                p->pos++;
                if (stack[depth - 1] < 2) perr(p, "an internal node needs at least two children");
                depth--;
                char *il; size_t iln;
                if (p_label(p, 0, &il, &iln)) free(il);
                p_branch(p);
                continue;
            }
            perr(p, "expected ',' or ')'");
        }
    }
done:
    p_skip(p);
    if (p_peek(p) == ';') { p->pos++; p_skip(p); }
    if (p->pos != p->n) perr(p, "unexpected content after the tree");
    free(stack);
    /* duplicates (profile_newick) */
    str *sorted = xmalloc((size_t)ntaxa * sizeof *sorted);
    memcpy(sorted, taxa, (size_t)ntaxa * sizeof *sorted);
    qsort(sorted, (size_t)ntaxa, sizeof *sorted, cmp_str);
    int ndup = 0;
    char dupmsg[4096] = "";
    for (int i = 1; i < ntaxa; i++)
        if (!cmp_str(&sorted[i], &sorted[i - 1]) && (i < 2 || cmp_str(&sorted[i - 1], &sorted[i - 2]))) {
            if (ndup < 10) {
                if (ndup) strncat(dupmsg, ", ", sizeof dupmsg - strlen(dupmsg) - 1);
                strncat(dupmsg, sorted[i].s, sizeof dupmsg - strlen(dupmsg) - 1);
            }
            ndup++;
        }
    if (ndup) fail("reference species tree must contain each taxon exactly once; duplicate taxa: %s", dupmsg);
    free(sorted);
    for (int i = 0; i < ntaxa; i++)
        if (memchr(taxa[i].s, '\n', taxa[i].len) || memchr(taxa[i].s, '\r', taxa[i].len))
            fail("species labels must not contain embedded line breaks");
    /* lookup tables */
    uint64_t maxv = 0, v;
    int nnum = 0;
    for (int i = 0; i < ntaxa; i++)
        if (canonical_decimal(taxa[i].s, taxa[i].len, &v)) { nnum++; if (v > maxv) maxv = v; }
    if (nnum && maxv < 64ull * 1024 * 1024 && maxv < 16ull * (uint64_t)ntaxa + 1024) {
        num_cap = maxv + 1;
        num_index = calloc(num_cap, sizeof *num_index);
        for (int i = 0; i < ntaxa; i++)
            if (canonical_decimal(taxa[i].s, taxa[i].len, &v)) num_index[v] = i + 1;
    } else {
        nnum = 0;
    }
    if (nnum < ntaxa) {
        hcap = 16;
        while (hcap < 2u * (uint32_t)ntaxa) hcap <<= 1;
        htab = calloc(hcap, sizeof *htab);
        for (int i = 0; i < ntaxa; i++) {
            if (num_cap && canonical_decimal(taxa[i].s, taxa[i].len, &v) && v < num_cap) continue;
            uint64_t h = hash_bytes(taxa[i].s, taxa[i].len);
            uint32_t j = (uint32_t)h & (hcap - 1);
            while (htab[j]) j = (j + 1) & (hcap - 1);
            htab[j] = i + 1;
        }
    }
}

/* ------------------------------------------------------------------ trees */

typedef struct { size_t a, b; } span;   /* tree text = input[a..b) before strip; b is after ';' */

static const uint8_t *IN;
static size_t INN;
static span *trees_;
static size_t ntrees;

/* per-tree result */
typedef struct {
    uint8_t *out;
    size_t outn;
    uint64_t leaves, changed;
    int err;               /* 0 ok, 1 split error, 2 mapping error, 3 needs exact split, 4 non-ASCII */
    char *msg;
    _Atomic int done;
} result;

static result *res;
static int exact_mode;     /* 0: split at every ';' (checked), 1: trees from the exact splitter */
static _Atomic int stop_all;

static int nworkers;
static uint64_t **observed;  /* per worker bitset */
static _Atomic size_t next_tree;
static size_t lookahead;
static _Atomic size_t written;  /* trees consumed by the sink */
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t cv_ready = PTHREAD_COND_INITIALIZER, cv_space = PTHREAD_COND_INITIALIZER;

static char *py_repr(const char *s, size_t n) {
    int has_sq = memchr(s, '\'', n) != NULL, has_dq = memchr(s, '"', n) != NULL;
    char q = (has_sq && !has_dq) ? '"' : '\'';
    char *o = xmalloc(4 * n + 3), *w = o;
    *w++ = q;
    for (size_t i = 0; i < n; i++) {
        unsigned char c = (unsigned char)s[i];
        if (c == '\\') { *w++ = '\\'; *w++ = '\\'; }
        else if (c == (unsigned char)q) { *w++ = '\\'; *w++ = (char)c; }
        else if (c == '\n') { *w++ = '\\'; *w++ = 'n'; }
        else if (c == '\r') { *w++ = '\\'; *w++ = 'r'; }
        else if (c == '\t') { *w++ = '\\'; *w++ = 't'; }
        else if (c < 32 || c == 127) w += sprintf(w, "\\x%02x", c);
        else *w++ = (char)c;
    }
    *w++ = q;
    *w = 0;
    return o;
}

static int is_delim(unsigned char c) {
    switch (c) {
    case '(': case ')': case ',': case ';': case ':': case '[': case ']': case ' ': case '\t': case '\n': case '\r':
        return 1;
    default:
        return 0;
    }
}

static inline void put_norm(uint8_t **w, const uint8_t *s, size_t n) {
    uint8_t *o = *w;
    memcpy(o, s, n);
    for (size_t i = 0; i < n; i++) if (o[i] == '\r' || o[i] == '\n') o[i] = ' ';
    *w = o + n;
}

static void tree_error(result *r, int kind, char *msg) {
    r->err = kind;
    r->msg = msg;
}

static void process_tree(size_t k, int wid) {
    result *r = &res[k];
    const uint8_t *seg = IN + trees_[k].a;
    size_t segn = trees_[k].b - trees_[k].a;
    uint8_t acc = 0;
    if (!exact_mode) {
        /* checks of the Python splitter for this segment: no quote/comment (else exact mode),
           depth never below zero, zero at the ';' */
        long depth = 0;
        for (size_t i = 0; i < segn; i++) {
            uint8_t c = seg[i];
            acc |= c;
            if (c == '\'' || c == '[') { tree_error(r, 3, NULL); return; }
            if (c == '(') depth++;
            else if (c == ')') {
                if (--depth < 0) { tree_error(r, 1, strdup("unbalanced Newick parentheses")); return; }
            }
        }
        if (acc & 0x80) { tree_error(r, 4, NULL); return; }
        if (depth) { tree_error(r, 1, strdup("tree ends before closing its parentheses")); return; }
    } else {
        for (size_t i = 0; i < segn; i++) acc |= seg[i];
        if (acc & 0x80) { tree_error(r, 4, NULL); return; }
    }
    /* strip (the tree ends with ';', so only leading whitespace) */
    while (segn && pyspace(*seg)) { seg++; segn--; }
    const uint8_t *s = seg;
    size_t n = segn;
    uint8_t *out = xmalloc(n + 2), *w = out;
    uint64_t leaves = 0, changed = 0;
    uint64_t *obs = observed[wid];
    size_t end = 0, i = 0;
    int expect = 1;
    char *lab = NULL;
    size_t labcap = 0;
    while (i < n) {
        uint8_t c = s[i];
        if (c == '(' || c == ',') { expect = 1; i++; continue; }
        if (c == ')') { expect = 0; i++; continue; }
        if (c == '[') {
            int d = 1;
            i++;
            while (i < n && d) {
                if (s[i] == '[') d++;
                else if (s[i] == ']') d--;
                i++;
            }
            continue;
        }
        if (pyspace(c) || c == ';' || c == ':') { i++; continue; }
        if (!expect) { i++; continue; }
        size_t start = i;
        int quoted = c == '\'';
        if (quoted) {
            i++;
            while (i < n) {
                if (s[i] == '\'') {
                    if (i + 1 < n && s[i + 1] == '\'') { i += 2; continue; }
                    i++;
                    break;
                }
                i++;
            }
        } else {
            while (i < n && !is_delim(s[i])) i++;
        }
        size_t stop = i;
        expect = 0;
        /* label */
        const char *L;
        size_t LN;
        if (quoted) {
            size_t tl = stop - start;
            const char *body = (const char *)s + start + 1;
            size_t bn = tl >= 2 ? tl - 2 : 0;
            if (labcap < bn + 1) { labcap = 2 * bn + 16; lab = realloc(lab, labcap); }
            size_t q = 0;
            for (size_t j = 0; j < bn; j++) {
                lab[q++] = body[j];
                if (body[j] == '\'' && j + 1 < bn && body[j + 1] == '\'') j++;
            }
            L = lab; LN = q;
        } else {
            L = (const char *)s + start; LN = stop - start;
        }
        int id = taxon_id(L, LN);
        size_t SN;
        if (id >= 0) {
            SN = LN;
        } else {
            /* ([0-9]+)_[0-9]+_[0-9]+ (fullmatch) */
            size_t j = 0, d1, d2, d3;
            while (j < LN && L[j] >= '0' && L[j] <= '9') j++;
            d1 = j;
            int ok = d1 > 0 && j < LN && L[j] == '_';
            if (ok) {
                j++;
                size_t s2 = j;
                while (j < LN && L[j] >= '0' && L[j] <= '9') j++;
                d2 = j - s2;
                ok = d2 > 0 && j < LN && L[j] == '_';
                if (ok) {
                    j++;
                    size_t s3 = j;
                    while (j < LN && L[j] >= '0' && L[j] <= '9') j++;
                    d3 = j - s3;
                    ok = d3 > 0 && j == LN;
                }
            }
            if (ok) id = taxon_id(L, d1);
            if (!ok || id < 0) {
                char *rep = py_repr(L, LN);
                char *m = xmalloc(strlen(rep) + 96);
                sprintf(m, "tree %zu: cannot map leaf %s to a reference species", k + 1, rep);
                free(rep);
                free(out);
                free(lab);
                tree_error(r, 2, m);
                return;
            }
            SN = d1;
            changed++;
        }
        leaves++;
        obs[id >> 6] |= 1ull << (id & 63);
        put_norm(&w, s + end, start - end);
        const str *sp = &taxa[id];
        if (quoted) {
            *w++ = '\'';
            for (size_t j = 0; j < sp->len; j++) {
                *w++ = (uint8_t)sp->s[j];
                if (sp->s[j] == '\'') *w++ = '\'';
            }
            *w++ = '\'';
        } else {
            memcpy(w, sp->s, SN);
            w += SN;
        }
        end = stop;
    }
    free(lab);
    if (!leaves) {
        free(out);
        char *m = xmalloc(64);
        sprintf(m, "tree %zu: no leaves", k + 1);
        tree_error(r, 2, m);
        return;
    }
    put_norm(&w, s + end, n - end);
    *w++ = '\n';
    r->out = out;
    r->outn = (size_t)(w - out);
    r->leaves = leaves;
    r->changed = changed;
}

static void *worker(void *arg) {
    int wid = (int)(intptr_t)arg;
    for (;;) {
        size_t k = atomic_fetch_add(&next_tree, 1);
        if (k >= ntrees) break;
        pthread_mutex_lock(&mu);
        while (k >= atomic_load(&written) + lookahead && !atomic_load(&stop_all)) pthread_cond_wait(&cv_space, &mu);
        pthread_mutex_unlock(&mu);
        if (!atomic_load(&stop_all)) process_tree(k, wid);
        else res[k].err = -1;   /* skipped after another tree failed */
        pthread_mutex_lock(&mu);
        atomic_store(&res[k].done, 1);
        if (res[k].err) atomic_store(&stop_all, 1), pthread_cond_broadcast(&cv_space);
        pthread_cond_broadcast(&cv_ready);
        pthread_mutex_unlock(&mu);
    }
    return NULL;
}

/* sink: write trees in order and hash them */
static int out_fd;
static sha256_ctx norm_ctx;
static uint64_t total_leaves, total_changed;

static void write_all(int fd, const uint8_t *p, size_t n) {
    while (n) {
        ssize_t w = write(fd, p, n > (1u << 30) ? (1u << 30) : n);
        if (w < 0) { if (errno == EINTR) continue; fail("[Errno %d] %s (writing the output)", errno, strerror(errno)); }
        p += w; n -= (size_t)w;
    }
}

static void *sink(void *arg) {
    (void)arg;
    for (size_t k = 0; k < ntrees; k++) {
        pthread_mutex_lock(&mu);
        while (!atomic_load(&res[k].done)) pthread_cond_wait(&cv_ready, &mu);
        pthread_mutex_unlock(&mu);
        result *r = &res[k];
        if (r->err) return NULL;   /* failing or skipped tree: the pass is decided in run_pass */
        sha256_update(&norm_ctx, r->out, r->outn);
        write_all(out_fd, r->out, r->outn);
        total_leaves += r->leaves;
        total_changed += r->changed;
        free(r->out);
        r->out = NULL;
        pthread_mutex_lock(&mu);
        atomic_store(&written, k + 1);
        pthread_cond_broadcast(&cv_space);
        pthread_mutex_unlock(&mu);
    }
    return NULL;
}

static sha256_ctx raw_ctx;
static void *raw_hasher(void *arg) {
    (void)arg;
    const size_t step = 64u << 20;
    for (size_t off = 0; off < INN; off += step)
        sha256_update(&raw_ctx, IN + off, INN - off < step ? INN - off : step);
    return NULL;
}

/* optimistic split: every ';' ends a tree */
static void split_semicolons(void) {
    size_t cap = 4096;
    trees_ = xmalloc(cap * sizeof *trees_);
    ntrees = 0;
    size_t a = 0;
    const uint8_t *p = IN, *e = IN + INN;
    while (p < e) {
        const uint8_t *q = memchr(p, ';', (size_t)(e - p));
        if (!q) break;
        if (ntrees == cap) { cap *= 2; trees_ = realloc(trees_, cap * sizeof *trees_); }
        trees_[ntrees].a = a;
        trees_[ntrees].b = (size_t)(q - IN) + 1;
        ntrees++;
        a = (size_t)(q - IN) + 1;
        p = q + 1;
    }
}

/* the exact splitter of prepare_gdl_input.py (byte stream; equivalent to its per-line loop) */
static const char *split_error;   /* exact splitter error, raised after the trees before it */
static void split_exact(void) {
    size_t cap = 4096;
    free(trees_);
    trees_ = xmalloc(cap * sizeof *trees_);
    ntrees = 0;
    int quoted = 0;
    long comments = 0, depth = 0;
    size_t a = 0;
    for (size_t i = 0; i < INN; i++) {
        uint8_t c = IN[i];
        if (c & 0x80) unsupported("gene trees are not ASCII");
        if (comments) {
            if (c == '[') comments++;
            else if (c == ']') comments--;
        } else if (quoted) {
            if (c == '\'') {
                if (i + 1 < INN && IN[i + 1] == '\'') i++;
                else quoted = 0;
            }
        } else if (c == '\'') quoted = 1;
        else if (c == '[') comments = 1;
        else if (c == '(') depth++;
        else if (c == ')') {
            if (--depth < 0) { split_error = "unbalanced Newick parentheses"; return; }
        } else if (c == ';') {
            if (depth) { split_error = "tree ends before closing its parentheses"; return; }
            if (ntrees == cap) { cap *= 2; trees_ = realloc(trees_, cap * sizeof *trees_); }
            trees_[ntrees].a = a;
            trees_[ntrees].b = i + 1;
            ntrees++;
            a = i + 1;
        }
    }
    int tail_blank = 1;
    for (size_t i = a; i < INN; i++) if (!pyspace(IN[i])) { tail_blank = 0; break; }
    if (quoted || comments || depth || !tail_blank) split_error = "unterminated Newick tree, quote, or comment";
}

/* Python's per-line splitter differs from the byte stream only through "''" split by a
   line end, which leaves the quote state the same either way; the trees are identical. */

static int run_pass(int threads) {
    res = calloc(ntrees ? ntrees : 1, sizeof *res);
    atomic_store(&next_tree, 0);
    atomic_store(&written, 0);
    atomic_store(&stop_all, 0);
    total_leaves = total_changed = 0;
    sha256_init(&norm_ctx);
    if (ftruncate(out_fd, 0) < 0 || lseek(out_fd, 0, SEEK_SET) < 0) fail("cannot truncate the output");
    nworkers = threads;
    lookahead = 4 * (size_t)threads + 8;
    size_t words = ((size_t)ntaxa + 63) / 64;
    observed = xmalloc((size_t)threads * sizeof *observed);
    for (int t = 0; t < threads; t++) observed[t] = calloc(words ? words : 1, 8);
    pthread_t *th = xmalloc((size_t)threads * sizeof *th), st;
    pthread_create(&st, NULL, sink, NULL);
    for (int t = 0; t < threads; t++) pthread_create(&th[t], NULL, worker, (void *)(intptr_t)t);
    for (int t = 0; t < threads; t++) pthread_join(th[t], NULL);
    pthread_mutex_lock(&mu);
    pthread_cond_broadcast(&cv_ready);
    pthread_mutex_unlock(&mu);
    pthread_join(st, NULL);
    free(th);
    /* lowest-numbered failing tree decides, as in the sequential script */
    for (size_t k = 0; k < ntrees; k++) {
        if (res[k].err == -1) {            /* skipped: check it now, in order */
            res[k].err = 0;
            process_tree(k, 0);
            free(res[k].out);
            res[k].out = NULL;
        }
        int e = res[k].err;
        if (!e) continue;
        if (e == 3) return 1;              /* redo with the exact splitter */
        if (e == 4) unsupported("gene trees are not ASCII");
        fail("%s", res[k].msg);
    }
    return 0;
}

/* ------------------------------------------------------------------ JSON */

static void json_str(FILE *f, const char *s, size_t n) {
    fputc('"', f);
    for (size_t i = 0; i < n; i++) {
        unsigned char c = (unsigned char)s[i];
        switch (c) {
        case '"': fputs("\\\"", f); break;
        case '\\': fputs("\\\\", f); break;
        case '\n': fputs("\\n", f); break;
        case '\r': fputs("\\r", f); break;
        case '\t': fputs("\\t", f); break;
        case '\b': fputs("\\b", f); break;
        case '\f': fputs("\\f", f); break;
        default:
            if (c < 0x20) fprintf(f, "\\u%04x", c);
            else if (c >= 0x80) unsupported("non-ASCII path or label");
            else fputc(c, f);
        }
    }
    fputc('"', f);
}

/* ------------------------------------------------------------------ main */

int main(int argc, char **argv) {
    const char *in = NULL, *ref = NULL, *outp = NULL, *meta = NULL;
    long expected = -1;
    int threads = 0;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i], *v = NULL;
        const char *names[] = {"--input", "--reference", "--output", "--metadata", "--expected-genes", "--threads"};
        int which = -1;
        for (int j = 0; j < 6; j++) {
            size_t l = strlen(names[j]);
            if (!strncmp(a, names[j], l) && (a[l] == 0 || a[l] == '=')) {
                which = j;
                if (a[l] == '=') v = a + l + 1;
                else if (i + 1 < argc) v = argv[++i];
                break;
            }
        }
        if (which < 0 || !v) {
            fprintf(stderr, "usage: %s --input F --reference F --output F --metadata F [--expected-genes N] [--threads N]\n", argv[0]);
            return 2;
        }
        switch (which) {
        case 0: in = v; break;
        case 1: ref = v; break;
        case 2: outp = v; break;
        case 3: meta = v; break;
        case 4: expected = strtol(v, NULL, 10); break;
        case 5: threads = atoi(v); break;
        }
    }
    if (!in || !ref || !outp || !meta) {
        fprintf(stderr, "usage: %s --input F --reference F --output F --metadata F [--expected-genes N] [--threads N]\n", argv[0]);
        return 2;
    }
    if (threads <= 0) {
        long np = sysconf(_SC_NPROCESSORS_ONLN);
        threads = np > 3 ? (int)np - 2 : 1;
    }
    sha256_select();
    char *rin = resolve_path(in), *rref = resolve_path(ref), *rout = resolve_path(outp), *rmeta = resolve_path(meta);
    if (!strcmp(rout, rin) || !strcmp(rout, rref) || !strcmp(rmeta, rin) || !strcmp(rmeta, rref) || !strcmp(rmeta, rout))
        fail("normalized output/metadata must not overwrite source data or each other");

    blob R = read_blob(ref);
    load_reference(R.p, R.n);
    sha256_ctx rc;
    sha256_init(&rc);
    sha256_update(&rc, R.p, R.n);
    char ref_hex[65];
    sha256_hex(&rc, ref_hex);

    blob I = read_blob(in);
    IN = I.p;
    INN = I.n;
    out_fd = open(outp, O_WRONLY | O_CREAT | O_TRUNC, 0666);
    if (out_fd < 0) fail("[Errno %d] %s: '%s'", errno, strerror(errno), outp);

    sha256_init(&raw_ctx);
    pthread_t rh;
    pthread_create(&rh, NULL, raw_hasher, NULL);

    exact_mode = 0;
    split_semicolons();
    /* tail after the last ';' must be blank (and the optimistic split needs it to be) */
    size_t tail = ntrees ? trees_[ntrees - 1].b : 0;
    int tail_ok = 1;
    for (size_t i = tail; i < INN; i++) {
        if (IN[i] & 0x80) unsupported("gene trees are not ASCII");
        if (!pyspace(IN[i])) tail_ok = 0;
    }
    int redo = !tail_ok;
    if (!redo) redo = run_pass(threads);
    if (redo) {
        exact_mode = 1;
        split_exact();
        run_pass(threads);
        if (split_error) fail("%s", split_error);
    }
    pthread_join(rh, NULL);
    if (!ntrees) fail("combined gene-tree file is empty");
    if (expected >= 0 && (long)ntrees != expected)
        fail("expected %ld gene trees, found %zu; refusing a partial dataset", expected, ntrees);
    if (close(out_fd) < 0) fail("[Errno %d] %s (closing the output)", errno, strerror(errno));

    char raw_hex[65], norm_hex[65];
    sha256_hex(&raw_ctx, raw_hex);
    sha256_hex(&norm_ctx, norm_hex);

    size_t words = ((size_t)ntaxa + 63) / 64;
    uint64_t *obs = calloc(words ? words : 1, 8);
    for (int t = 0; t < nworkers; t++)
        for (size_t w = 0; w < words; w++) obs[w] |= observed[t][w];
    int nobs = 0;
    for (int i = 0; i < ntaxa; i++) nobs += (int)((obs[i >> 6] >> (i & 63)) & 1);
    str *missing = xmalloc((size_t)(ntaxa - nobs + 1) * sizeof *missing);
    int nmiss = 0;
    for (int i = 0; i < ntaxa; i++) if (!((obs[i >> 6] >> (i & 63)) & 1)) missing[nmiss++] = taxa[i];
    qsort(missing, (size_t)nmiss, sizeof *missing, cmp_str);

    FILE *f = fopen(meta, "w");
    if (!f) fail("[Errno %d] %s: '%s'", errno, strerror(errno), meta);
    fputs("{\n  \"policy\": \"exact reference species label, otherwise SimPhy species_locus_copy -> species\",\n", f);
    fputs("  \"original_input\": ", f); json_str(f, rin, strlen(rin)); fputs(",\n", f);
    fputs("  \"reference_tree\": ", f); json_str(f, rref, strlen(rref)); fputs(",\n", f);
    fprintf(f, "  \"input_sha256\": \"%s\",\n", raw_hex);
    fprintf(f, "  \"reference_sha256\": \"%s\",\n", ref_hex);
    fprintf(f, "  \"normalized_sha256\": \"%s\",\n", norm_hex);
    fprintf(f, "  \"gene_trees\": %zu,\n", ntrees);
    fprintf(f, "  \"gene_leaves\": %llu,\n", (unsigned long long)total_leaves);
    fprintf(f, "  \"renamed_leaves\": %llu,\n", (unsigned long long)total_changed);
    fprintf(f, "  \"observed_species\": %d,\n", nobs);
    fprintf(f, "  \"reference_species\": %d,\n", ntaxa);
    if (!nmiss) fputs("  \"missing_species\": []\n}\n", f);
    else {
        fputs("  \"missing_species\": [\n", f);
        for (int i = 0; i < nmiss; i++) {
            fputs("    ", f);
            json_str(f, missing[i].s, missing[i].len);
            fputs(i + 1 < nmiss ? ",\n" : "\n", f);
        }
        fputs("  ]\n}\n", f);
    }
    if (fclose(f)) fail("cannot write the metadata");
    printf("Prepared %zu gene trees; %d/%d reference species; %llu copy labels normalized.\n", ntrees, nobs, ntaxa,
           (unsigned long long)total_changed);
    if (nmiss) fputs("Warning: species absent from the gene-tree union; strict RF may be unavailable.\n", stderr);
    return 0;
}
