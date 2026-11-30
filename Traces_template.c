//
//  Traces_template.c
//  
//
//  Created by Adolfo on 21/12/20.
//

#define USAGE "xxxxxx [-S#:#sixF#o#m#n#r#:#[r#]d#g] [infile [outfile.dot [outfile.dre]]]"

#define HELPTEXT \
" Read graphs and partition in dreadnaut format.\n"

/*************************************************************************/

#include "gtools.h"    /* which includes nauty.h, which includes stdio.h */
#include "nautinv.h"
#include "schreier.h"
#include "traces.h"
#include "math.h"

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

/**************************************************************************/

#if MAXN
int lab[MAXN];
int ptn[MAXN];
#else
DYNALLSTAT(int, lab, lab_sz);
DYNALLSTAT(int, ptn, ptn_sz);
#endif

DEFAULTOPTIONS_TRACES(traces_opts);
TracesStats traces_stats;

typedef struct linked_list {
    int index;
	int weight;
    struct linked_list *next;
} linked_list;

// sparsegraph *create_graph(sparsegraph starting_graph) {
//     sparsegraph *g;
//     SG_INIT(g);

//     int n = starting_graph.nv;
//     int m = starting_graph.nde;
//     for (int i = 0; i < n; i++) {
//         n += 2 * starting_graph.d[i];
//         m += 2 * starting_graph.d[i];
//     }
//     SG_ALLOC(g, n, m, "create_graph");
//     g->nv = n;
//     g->nde = m; 
//     return g;
// }

void	generate_output_file(sparsegraph *g, char *filename, int *lab, int *ptn)
{
	FILE *outputfile = fopen(filename, "w");

	fprintf(outputfile, "n=%d g\n", g->nv);
	for (int i = 0; i < g->nv; i++)
	{
		fprintf(outputfile, "%d :", i);
		for (int j = g->v[i]; j < g->v[i] + g->d[i]; j++)
		{
			fprintf(outputfile, " %d", g->e[j]);
		}
		fprintf(outputfile, ";\n");
	}
	fprintf(outputfile, "f = [");
	for (int i = 0; i < g->nv; i++)
	{
		while(ptn[i] == 1)
		{
			fprintf(outputfile, " %d", lab[i]);
			i++;
		}
		fprintf(outputfile, " %d", lab[i]);
		if (i != g->nv - 1)
			fprintf(outputfile, " |");
	}
	fprintf(outputfile, "]");
}

void copy_array_v(size_t *dest, size_t *src, int len) {
    for (int i = 0; i < len; i++) {
        dest[i] = src[i];
    }
}

void copy_array_e(int *dest, const int *src, int len) {
    for (int i = 0; i < len; i++) {
        dest[i] = src[i];
    }
}

static int compare_ints(const void *left, const void *right)
{
    int first = *(const int *)left;
    int second = *(const int *)right;

    return (first > second) - (first < second);
}

void print_array(int *array, int length) {
    printf("[");
    for (int i = 0; i < length; i++) {
        printf("%d", array[i]);
        if (i < length - 1) {
            printf(", ");
        }
    }
    printf("]\n");
}

int    setup_v(size_t *v, sparsegraph *starting_graph)
{
    int a = 0;

    for (int i = 0; i < starting_graph->nv; i++)
    {
        v[i] = a;
        a += starting_graph->d[i];
    }
    return starting_graph->nv;
}

void    setup_d(int *d, sparsegraph *g, sparsegraph *starting_graph)
{
    for (int i = 0; i < g->nv; i++)
    {
        if (i < starting_graph->nv)
            d[i] = starting_graph->d[i];
        else
            d[i] = 1;
    }
}

void    setup_ptn_lab(int *ptn, int *lab, int nv, int m, linked_list *weight_list)
{
    for (int i = 0; i < nv; i++)
    {
        lab[i] = i;
        ptn[i] = 1;
    }
    ptn[nv - 1] = 0;
	for (int i = nv; i < nv + (m - nv) / 2; i++)
	{
		ptn[i] = 1;
	}
	ptn[nv + (m - nv) / 2 - 1] = 0;
    if (weight_list != NULL)
    {
	while (weight_list->next != NULL)
	{
		for (int i = weight_list->index; i < weight_list->next->index; i++)
		{
			ptn[i] = 1;
		}
		ptn[weight_list->next->index - 1] = 0;
		weight_list = weight_list->next;
	}
}
	for (int i = weight_list->index; i < m; i++)
	{
		ptn[i] = 1;
	}
	ptn[m - 1] = 0;
}

void print_linked_list(linked_list *list)
{
	linked_list *current = list;
	while (current != NULL)
	{
		printf("Index: %d, Weight: %d\n", current->index, current->weight);
		current = current->next;
	}
}

void	setup_weights_list(sparsegraph *g, sparsegraph *starting_graph, linked_list *list)
{
	int	index = starting_graph->nv + (g->nv - starting_graph->nv)/2;
	int weight_amount = 0;
    int *sorted = malloc((size_t)starting_graph->wlen * sizeof(*sorted));
    if (sorted == NULL)
        gt_abort(">E count_distinct_elements: allocation failed\n");

    copy_array_e(sorted, starting_graph->w, starting_graph->wlen);
	print_array(sorted, starting_graph->wlen);
	int j = 0;
	for (int i = 0; i < starting_graph->vlen - 1; i++)
	{
		j = starting_graph->v[i] + starting_graph->d[i];
		while (j < starting_graph->wlen - 1 && j < starting_graph->v[i + 1])
		{
			sorted[j] = -2000000002;
			j++;
		}
	}
	for (int i = starting_graph->v[starting_graph->vlen - 1] + starting_graph->d[starting_graph->vlen - 1]; i < starting_graph->wlen; i++)
	{
		sorted[i] = -2000000002;
	}
    printf("printing pre sorted array\n");
	print_array(sorted, starting_graph->wlen);
    qsort(sorted, (size_t)starting_graph->wlen, sizeof(*sorted), compare_ints);
    printf("printing post sorted array\n");
	print_array(sorted, starting_graph->wlen);

	for (int i = 0; i < starting_graph->wlen ; i++)
	{
		if (sorted[i] == -2000000002)
			continue;
		weight_amount = 1;
		while (i < starting_graph->wlen - 1 && sorted[i] == sorted[i+1] )
		{
			weight_amount++;
			i++;
		}
		list->index = index;
		index += weight_amount;
		list->weight = sorted[i];
		if (i == starting_graph->wlen - 1)
		{
			list->next = NULL;
			break;
		}
		linked_list *node = (linked_list *)calloc(1,sizeof(linked_list));
		if (!node)
			gt_abort(">E memory error\n");
		list->next = node;
		list = list->next;
	}
    free(sorted);
}


int	get_weight_index(linked_list *list, int weight)
{
	linked_list *current = list;
	while (current != NULL)
	{
		if (current->weight == weight)
			return current->index;
		current = current->next;
	}
	return -1; // Weight not found
}

void free_linked_list(linked_list **list)
{
	linked_list *current;

	if (list == NULL)
		return;

	while (*list != NULL)
	{
		current = *list;
		*list = current->next;
		free(current);
	}
}

void    set_edges(sparsegraph *g, sparsegraph *starting_graph, int *lab, int *ptn)
{
    int current_new_node = starting_graph->nv;
    int si_edges = 0;
    int si_v = 0;
    int e[g->elen];
    int d[g->dlen];
    size_t index = 0;
    size_t v[g->vlen];
    size_t d_count;
	linked_list *weight_list;
	size_t colour_index = starting_graph->nv;

	weight_list = (linked_list *) malloc(sizeof(linked_list));

	if (!weight_list)
		gt_abort(">E memory error\n");
	setup_weights_list(g, starting_graph, weight_list);
    printf("printing weight_list\n");
	print_linked_list(weight_list);
	memset(lab, -2000000002, g->nv *sizeof(int));
    setup_ptn_lab(ptn, lab, starting_graph->nv, g->nv, weight_list);
    memset(e, -1, g->elen * sizeof(int)); //debug
    setup_d(d, g, starting_graph);
    si_v = setup_v(v, starting_graph);
    si_edges = starting_graph->elen; // offset for the new nodes added at the beginning
    for (int i = 0; i < starting_graph->nv; i++) 
    {
        index =0;
        d_count = 0;
        for (int j = 0; j < starting_graph->d[i]; j++)
        {
            if (current_new_node == 5)
                printf("test\n");
            if (starting_graph->w[starting_graph->v[i] + j] < 0) continue;
            d_count++;

            int vicino = starting_graph->e[starting_graph->v[i] + j];

			int weight_index = get_weight_index(weight_list, starting_graph->w[starting_graph->v[i] + j]);
			printf("weight_index = %d\n", weight_index);
			while(lab[weight_index] != -16843010 && lab[weight_index] != -2000000002 && weight_index < g->nv)
				weight_index++;
			printf("weight_index = %d\n", weight_index);
			//printf("nv = %d\n", g->nv);
			lab[weight_index] = current_new_node;
            e[v[i] + index++] = current_new_node++;
            v[si_v++] = si_edges;
			lab[colour_index++] = current_new_node;
            e[si_edges++] = current_new_node++;
            v[si_v++] = si_edges;
            e[si_edges++] = vicino;
        }
        d[i] = d_count;
    }
    copy_array_e(g->e, e, g->elen);
    copy_array_v(g->v, v, g->vlen);
    copy_array_e(g->d, d, g->dlen);
	print_array(lab, g->nv);
	print_array(ptn, g->nv);
    free_linked_list(&weight_list);

}

static void
print_orbits(const char *name, const int *orbits, int n)
{
    boolean *printed = calloc((size_t)n, sizeof(*printed));

    if (printed == NULL)
        gt_abort(">E memory error\n");

    printf("\nOrbite di %s:\n", name);
    for (int i = 0; i < n; ++i)
    {
        if (printed[i])
            continue;

        printf("  {");
        for (int j = 0; j < n; ++j)
        {
            if (orbits[j] == orbits[i])
            {
                if (printed[j])
                    continue;
                if (j != i)
                    printf(", ");
                printf("%d", j);
                printed[j] = TRUE;
            }
        }
        printf("}\n");
    }

    free(printed);
}

static void
calculate_orbits(const char *name, sparsegraph *graph, int *lab, int *ptn,
                 boolean digraph)
{
    int *orbits = malloc((size_t)graph->nv * sizeof(*orbits));
    TracesOptions options = traces_opts;
    TracesStats stats;

    if (orbits == NULL)
        gt_abort(">E memory error\n");

    options.digraph = digraph;
    options.getcanon = FALSE;
    options.writeautoms = FALSE;
    options.verbosity = 0;
    Traces(graph, lab, ptn, orbits, &options, &stats, NULL);
    print_orbits(name, orbits, graph->nv);
    printf("  Numero di orbite: %d\n", stats.numorbits);

    free(orbits);
}

void print_simple_graph_edges(const sparsegraph *graph)
{
    printf("\nCollegamenti del grafo semplice:\n");
    for (int vertex = 0; vertex < graph->nv; vertex++)
    {
        printf("  %d: ", vertex);
        for (int edge = 0; edge < graph->d[vertex]; edge++)
        {
            if (edge > 0)
                printf(", ");
            printf("%d", graph->e[graph->v[vertex] + edge]);
        }
        printf("\n");
    }
}

void print_weighted_digraph(const sparsegraph *graph)
{
    int printed_edges = 0;

    printf("\nArchi del grafo orientato pesato:\n");
    for (int vertex = 0; vertex < graph->nv; vertex++)
    {
        for (int edge = 0; edge < graph->d[vertex]; edge++)
        {
            size_t edge_index = graph->v[vertex] + edge;

            if (edge_index >= (size_t)graph->elen)
                continue;

            printf("  %d -[", vertex);
            if (graph->w != NULL && edge_index < (size_t)graph->wlen)
                printf("%d", graph->w[edge_index]);
            else
                printf("?");
            printf("]-> %d\n", graph->e[edge_index]);
            printed_edges++;
        }
    }

    if (printed_edges == 0)
        printf("  (nessun arco)\n");
}

int
main(int argc, char *argv[])
{
    int i, j;
    int m, n, c;
    int inputcells;
    int argnum, initorg, refcode;
    boolean badargs;
    boolean sswitch;
    char *arg, sw;
    char *infilename, *outfilename;
    FILE *infile, *outfile;
    char s[10];
    sparsegraph g, g1, canong;
    
    HELP;
    
    sswitch = FALSE;
    infilename = outfilename = NULL;
    initorg = 0;
    argnum = 0;
    badargs = FALSE;
    
    for (j = 1; !badargs && j < argc; ++j)
    {
        arg = argv[j];
        if (arg[0] == '-' && arg[1] != '\0')
        {
            ++arg;
            while (*arg != '\0')
            {
                sw = *arg++;
                SWBOOLEAN('s',sswitch)
                else badargs = TRUE;
            }
        }
        else
        {
            ++argnum;
            if      (argnum == 1) infilename = arg;
            else if (argnum == 2) outfilename = arg;
            else                  badargs = TRUE;
        }
    }
    
    if (labelorg < 0) gt_abort(">E dretodot: negative origin forbidden\n");
    
    if (badargs || argnum > 3)
    {
        fprintf(stderr, ">E Usage: %s\n", USAGE);
        GETHELP;
        exit(1);
    }
    
    if (!infilename || infilename[0] == '-')
    {
        infilename = "stdin";
        infile = stdin;
    }
    else if ((infile = fopen(infilename, "r")) == NULL)
    {
        fprintf(stderr, "Can't open input file %s\n", infilename);
        gt_abort(NULL);
    }
    
    if (!outfilename || outfilename[0] == '-')
    {
        outfilename = "stdout";
        outfile = stdout;
    }
    else if ((outfile = fopen(outfilename, "w")) == NULL)
    {
        fprintf(stderr, "Can't open output file %s\n", outfilename);
        gt_abort(NULL);
    }
    
    labelorg = initorg;
    
    while (fscanf(infile, "%1s", s) == 1)
    {
        if (s[0] == 'n')
        {
            if (fscanf(infile, "%1s", s) == 1 && s[0] != '=')
                ungetc(s[0], infile);
            if (fscanf(infile, "%d", &n) != 1)
            {
                fprintf(stderr, ">E dretodot: invalid n=# command\n");
                gt_abort(NULL);
            }
            if (n <= 0)
                gt_abort(">E dretodot: n can't be <= 0\n");
        }
        else if (s[0] == '"')
        {
            while ((c = getc(infile)) != '"' && c != EOF) {}
        }
        else if (s[0] == '!')
        {
            while ((c = getc(infile)) != '\n' && c != EOF) {}
        }
        else if (s[0] == '$')
        {
            if ((s[0] = getc(infile)) == '$')
                labelorg = initorg;
            else
            {
                if (s[0] != '=') ungetc(s[0], infile);
                if (fscanf(infile, "%d", &labelorg) != 1)
                    gt_abort(">E dretodot: invalid $=# command\n");
                if (labelorg < 0)
                    gt_abort(">E dretodot: must have labelorg >= 0\n");
            }
        }
        else if (s[0] == 'd') {
            traces_opts.digraph = TRUE;
            continue;
        }
        else if (s[0] == 'g' || (s[0] >= '0' && s[0] <= '9')
                 || s[0] == ';')
        {
            if (n < 0)
                gt_abort(">E dretodot: g command before n is defined\n");
            if (s[0] != 'g') ungetc(s[0], infile);
            m = (n + WORDSIZE - 1) / WORDSIZE;
            
#if MAXN
            if (n > MAXN || m > MAXM)
                gt_abort(">E n or m too big\n");
#else
            DYNALLOC2(int, lab, lab_sz, n, m, "Nome_programma");
            DYNALLOC2(int, ptn, ptn_sz, n, m, "Nome_programma");
#endif
            
            unitptn(lab,ptn,&inputcells,n);
            
            SG_INIT(g);
            SG_INIT(g1);
            SG_INIT(canong);
            //readgraph_sg(infile, &g, FALSE, FALSE, 0, n);
            readgraph_swg_traces(infile,&g,traces_opts.digraph,TRUE,
                                 traces_opts.linelength,n);
        }
        else if (s[0] == 'f') {
            readptn(infile, lab, ptn, &inputcells, FALSE, n);
            if (inputcells > 1) {
                traces_opts.defaultptn = FALSE;
            } else {
                traces_opts.defaultptn = TRUE;
            }
        }
        else
        {
            fprintf(stderr, ">E dretodot: invalid command \"%s\"\n", s);
            gt_abort(NULL);
        }
    }
    
    fclose(infile);
    
    /* da qui comincia il programma vero e proprio */
	printf("\nd =[");
    for (i=0; i<g.dlen; i++) {
        printf("%d ", g.d[i]);
    }
    printf("]\n");
    printf("\nv =[");
    for (i=0; i<g.vlen; i++) {
        printf("%d ", g.v[i]);
    }
    printf("]\n");
    printf("e =[");
    for (i=0; i<g.elen; i++) {
        printf("%d ", g.e[i]);
    }
    printf("]\n");
    printf("w =[");
    for (i=0; i<g.wlen; i++) {
        printf("%d ", g.w[i]);
    }
    printf("]\n");
    print_weighted_digraph(&g);

    sparsegraph simple_graph;
    SG_INIT(simple_graph);

    int n1 = g.nv;
    int m1 = g.elen;
    for (int i = 0; i < g.vlen; i++)
    {
        for (int j = 0; j < g.d[i]; j++)
        {
            n1 += 2 * (g.w[g.v[i] + j] != -2000000002);
            m1 += 2 * (g.w[g.v[i] + j] != -2000000002);
        }
    }
    //m1 += n1 - g.nv;
    SG_ALLOC(simple_graph, n1, m1, "create_graph");
    simple_graph.nv = n1;
    simple_graph.nde = (m1-g.elen)/2*3;
    simple_graph.elen = m1;
    simple_graph.vlen = n1;

    printf("new_graph nde = %d nv = %d\n", simple_graph.nde, simple_graph.nv);

	int simple_lab[n1];
	int simple_ptn[n1];
	printf("n1 = %d\n", n1);
    set_edges(&simple_graph, &g, simple_lab, simple_ptn);
	char	filename[100];
	strcpy(filename, "simple_");
	strcat(filename, argv[1]);
	generate_output_file(&simple_graph, filename , simple_lab, simple_ptn);


    /*
    print_simple_graph_edges(&simple_graph);


    printf("\nd =[");
    for (i=0; i<simple_graph.dlen; i++) {
        printf("%d ", simple_graph.d[i]);
    }
    printf("]\n");
    printf("\nv =[");
    for (i=0; i<simple_graph.vlen; i++) {
        printf("%d ", simple_graph.v[i]);
    }
    printf("]\n");
    printf("e =[");
    for (i=0; i<simple_graph.elen; i++) {
        printf("%d ", simple_graph.e[i]);
    }
    printf("]\n");
    printf("w =[");
    for (i=0; i<simple_graph.wlen; i++) {
        printf("%d ", simple_graph.w[i]);
    }
    printf("]\n");
    */
    SG_FREE(simple_graph);
    SG_FREE(g);
    return 0;
}
