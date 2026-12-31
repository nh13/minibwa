// Built by idx-len-load.sh. Tries the native index loaders on <prefix> and prints how many accept it. A second
// argument loads the --meth index.
#include <stdio.h>
#include "mbpriv.h"
#include "regime.h"

static int try_load(const char *name, mb_idx_t *idx)
{
	printf("%s: %s\n", name, idx? "loaded" : "refused");
	if (idx == 0) return 0;
	mb_idx_destroy(idx);
	return 1;
}

int main(int argc, char *argv[])
{
	mb_regime_t rg[8];
	int i, n, n_ok = 0, is_meth = argc > 2;
	if (argc < 2) return 2;
	n = mb_regime_discover(argv[1], is_meth, 0, rg, 8);
	n_ok += try_load("mb_idx_load", mb_idx_load(argv[1], is_meth));
	n_ok += try_load("mb_idx_load_mmap", mb_idx_load_mmap(argv[1], is_meth, 0));
	for (i = 0; i < n; ++i) {
		n_ok += try_load(rg[i].name, mb_idx_load_regime(argv[1], &rg[i], 0, 0));
		n_ok += try_load(rg[i].name, mb_idx_load_regime(argv[1], &rg[i], 1, 0));
	}
	printf("%d of %d loads succeeded\n", n_ok, 2 + 2 * n);
	return 0;
}
