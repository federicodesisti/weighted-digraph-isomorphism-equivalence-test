#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "generator.h"

typedef unsigned __int128 u128;

static inline uint64_t mul_mod(uint64_t a, uint64_t b, uint64_t mod) {
    return (uint64_t)(((u128)a * b) % mod);
}

static inline uint64_t add_mod(uint64_t a, uint64_t b, uint64_t mod) {
    return (uint64_t)(((u128)a + b) % mod);
}

static uint64_t pow_mod(uint64_t base, uint64_t exp, uint64_t mod) {
    u128 res = 1;
    u128 cur = base % mod;
    while (exp > 0) {
        if (exp & 1ULL) {
            res = (res * cur) % mod;
        }
        cur = (cur * cur) % mod;
        exp >>= 1;
    }
    return (uint64_t)res;
}

static uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b != 0) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static uint64_t rand_range(uint64_t low, uint64_t high) {
    /* Combina due chiamate a rand() per coprire meglio lo spazio a 64 bit */
    u128 r = ((u128)(uint32_t)rand() << 32) | (u128)(uint32_t)rand();
    uint64_t span = high - low + 1;
    return low + (uint64_t)(r % span);
}

static bool is_prime_mr(uint64_t n) {
    if (n < 2) return false;

    static const uint64_t small_primes[] = {
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37
    };
    for (size_t i = 0; i < sizeof(small_primes) / sizeof(small_primes[0]); ++i) {
        if (n == small_primes[i]) return true;
        if (n % small_primes[i] == 0) return false;
    }

    uint64_t d = n - 1;
    int s = 0;
    while ((d & 1ULL) == 0) {
        d >>= 1;
        ++s;
    }

    /* Basi sufficienti per determinismo completo su uint64_t */
    static const uint64_t bases[] = {
        2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL
    };

    for (size_t i = 0; i < sizeof(bases) / sizeof(bases[0]); ++i) {
        uint64_t a = bases[i];
        if (a % n == 0) continue;

        uint64_t x = pow_mod(a, d, n);
        if (x == 1 || x == n - 1) continue;

        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = mul_mod(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

/*
 * Restituisce un fattore non banale di n (non necessariamente primo).
 * Se n <= 1 oppure n è primo, restituisce 0.
 */
uint64_t pollard_rho(uint64_t n) {
    if (n <= 1) return 0;
    if ((n & 1ULL) == 0) return 2;
    if (is_prime_mr(n)) return 0;

    const int BATCH_SIZE = 128;

    for (;;) {
        uint64_t c = rand_range(1, n - 1);
        uint64_t x = rand_range(0, n - 1);
        uint64_t y = x;
        uint64_t d = 1;

        while (d == 1) {
            uint64_t x_backup = x;
            uint64_t y_backup = y;
            uint64_t prod = 1;

            for (int i = 0; i < BATCH_SIZE; ++i) {
                /* x = (x^2 + c) mod n */
                x = add_mod(mul_mod(x, x, n), c, n);
                /* y = f(f(y)) */
                y = add_mod(mul_mod(y, y, n), c, n);
                y = add_mod(mul_mod(y, y, n), c, n);

                uint64_t diff = (x >= y) ? (x - y) : (y - x);
                prod = mul_mod(prod, diff, n);
                if (prod == 0) break;
            }

            d = gcd_u64(prod, n);

            /* Se prod ha azzerato modulo n, risale passo-passo sull'ultimo blocco */
            if (d == n) {
                x = x_backup;
                y = y_backup;
                d = 1;
                while (d == 1) {
                    x = add_mod(mul_mod(x, x, n), c, n);
                    y = add_mod(mul_mod(y, y, n), c, n);
                    y = add_mod(mul_mod(y, y, n), c, n);

                    uint64_t diff = (x >= y) ? (x - y) : (y - x);
                    d = gcd_u64(diff, n);
                }
            }
        }

        if (d != n) {
            return d;
        }
        /* Se d == n, cambia c e riprova */
    }
}