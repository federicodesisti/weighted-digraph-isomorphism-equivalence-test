#define USAGE "xxxxxx [-S#:#sixF#o#m#n#r#:#[r#]d#g] [infile [outfile.dot [outfile.dre]]]"

#define HELPTEXT \
" Read graphs and partition in dreadnaut format.\n"

/*************************************************************************/

#include "gtools.h"    /* which includes nauty.h, which includes stdio.h */
#include "nautinv.h"
#include "schreier.h"
#include "traces.h"
#include "math.h"
#include "generator.h"

#define SS(n, sing, plur)  (n), ((n) == 1?(sing):(plur))

extern int labelorg;

#define SORT_OF_SORT 1
#define SORT_TYPE1 int
#define SORT_NAME sortints
#include "sorttemplates.c"

#define SORT_OF_SORT 2
#define SORT_NAME sort2ints
#define SORT_TYPE1 int
#define SORT_TYPE2 int
#include "sorttemplates.c"

void	generate_output_file_weighted(sparsegraph *g, char *filename)
{
	FILE *outputfile = fopen(filename, "w");

	fprintf(outputfile, "n=%d dg\n", g->nv);
	for (int i = 0; i < g->nv; i++)
	{
		fprintf(outputfile, "%d :", i);
		for (int j = g->v[i]; j < g->v[i] + g->d[i]; j++)
		{
			fprintf(outputfile, "w%d %d", g->w[j], g->e[j]);
		}
		fprintf(outputfile, ";\n");
	}
}
/*
n = vetrici alla base della piramide
*/
void    bipyramid_graph_gen(int n)
{
    sparsegraph g;

    SG_INIT(g);
    SG_ALLOC(g, n + 2, n * 3, "create_graph");
    g.nv = n + 2;
    g.nde = n * 3;
    g.elen = n * 3;
    g.vlen = n + 2;
    g.w = (int *)malloc(sizeof(int) * g.nde);
    g.d[g.nv-2] = n;
    g.d[g.nv-1] = n;
    g.v[g.nv-2] = n;
    g.v[g.nv - 1] = 2 * n;
    for (int i = 0; i < n; i++)
    {
        g.e[n + i] = i;
        g.e[2 * n + i] = i;
        g.d[i] = 1;
        g.v[i] = i;
        g.e[i] = i + 1;
        if (i == g.nv - 3)
            g.e[i] = 0;
        g.w[i] = i;
        g.w[n + i] = i;
        g.w[2 * n + i] = i;
    }
    generate_output_file_weighted(&g, "bipyramid_graph.dre");
}

void    circle_graph_gen(int nv)
{
    // nv non deve essere primo
    sparsegraph g;
    uint64_t    factor;         

    factor = pollard_rho(nv);
    SG_INIT(g);
    SG_ALLOC(g, nv, nv, "create_graph");
    g.nv = nv;
    g.nde = nv;
    g.elen = nv;
    g.vlen = nv;
    g.w = (int *)malloc(sizeof(int) * nv);
    for (int i = 0; i < nv; i++)
    {
        g.d[i] = 1;
        g.v[i] = i;
        g.e[i] = i + 1;
        if (i == nv - 1)
            g.e[i] = 0;
        g.w[i] = i % (nv / factor);
    }
    generate_output_file_weighted(&g, "circle_graph.dre");
}

int main(int argc, char**argv)
{
    if (!strncmp(argv[1], "circle", 7))
    {
        circle_graph_gen(atoi(argv[2]));
    }
    else if (!strncmp(argv[1], "pyramid", strlen("pyramid")))
    {
        bipyramid_graph_gen(atoi(argv[2]));
    }
    else
        printf("errore\n");
}