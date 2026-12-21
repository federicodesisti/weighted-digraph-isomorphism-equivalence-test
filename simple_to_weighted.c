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

void    clean_up(sparsegraph *weighted_graph)
{
    size_t *new_v;
    sg_weight *new_w;
    int *new_e;
    int *new_d;
    int nv = 0;
    int elen = 0;

    for (int i = 0; i < fmax(weighted_graph->elen, weighted_graph->vlen); i++)
    {
        if (i < weighted_graph->vlen && weighted_graph->v[i] != -1)
            nv++;
        if (i < weighted_graph->elen && weighted_graph->e[i] != -1)
            elen++;
    }
    new_w = (sg_weight *)malloc(sizeof(sg_weight) * elen);
    new_v = (size_t *)malloc(sizeof(size_t) * nv);
    new_d = (int *)malloc(sizeof(int) * nv);
    new_e = (int *)malloc(sizeof(int) * elen);

    for (int i = 0; i < fmax(elen, nv); i++)
    {
        if (i < nv)
        {
            new_v[i] = weighted_graph->v[i];
            new_d[i] = weighted_graph->d[i];
        }
        if (i < elen)
        {
            new_e[i] = weighted_graph->e[i];
            new_w[i] = weighted_graph->w[i];
        }
        
    }
    free(weighted_graph->v);
    free(weighted_graph->e);
    free(weighted_graph->w);
    free(weighted_graph->d);
    weighted_graph->v = new_v;
    weighted_graph->e = new_e;
    weighted_graph->w = new_w;
    weighted_graph->d = new_d;
    weighted_graph->elen = elen;
    weighted_graph->nv = nv;
    weighted_graph->wlen = elen;
    weighted_graph->vlen = nv;
    weighted_graph->dlen = nv;
}
/*
void    clean_up(sparsegraph *weighted_graph)
{
    size_t *new_v;
    sg_weight *new_w;
    int *new_e;
    int *new_d;
    int nv = 0;
    int elen = 0;
    int index = 0;

    for (int i = 0; i < weighted_graph->elen; i++)
    {
        if (i < weighted_graph->vlen && weighted_graph->v[i] != -1)
            nv++;
        if (weighted_graph->e[i] != -1)
            elen++;
    }
    new_w = (sg_weight *)malloc(sizeof(sg_weight) * elen);
    new_v = (size_t *)malloc(sizeof(size_t) * nv);
    new_d = (int *)malloc(sizeof(int) * nv);
    new_e = (int *)malloc(sizeof(int) * elen);

    new_v[0] = 0;
    for (int i = 0; i < weighted_graph->elen; i++)
    {
        if (i < weighted_graph->nv)
        {
            // new_v[i] = weighted_graph->v[i];
            // new_d[i] = weighted_graph->d[i];
        }
        new_e[i] = weighted_graph->e[i];
        new_w[i] = weighted_graph->w[i];
    }
    // free(weighted_graph->v);
    free(weighted_graph->e);
    free(weighted_graph->w);
    // free(weighted_graph->d);
    // weighted_graph->v = new_v;
    weighted_graph->e = new_e;
    weighted_graph->w = new_w;
    // weighted_graph->d = new_d;
    weighted_graph->elen = elen;
    weighted_graph->nv = nv;
    weighted_graph->wlen = elen;
    weighted_graph->vlen = nv;
    weighted_graph->dlen = nv;
}*/

int     get_mapped_node(int simple_graph_node, int *map, int seen_nodes, int total_2_degree)
{
    if (!map[simple_graph_node])
        map[simple_graph_node] = (seen_nodes - total_2_degree - 1) + 1;
    return (map[simple_graph_node] - 1);
}

/*
    @return index of parent of new_node with the index of the weighted graph
    seen_nodes non conta quelli di grado 2
*/
int     get_parent_index(int *discovered, int lenght, int depth, int degree_2_nodes)
{
    size_t  deeper_nodes = 0;
    int     seen_nodes = 0;

    for (int i = 0; i < lenght; i++)
    {
        if (discovered[i] >= depth)
            deeper_nodes++;
        seen_nodes += (discovered[i] > 0);
    }
    return(seen_nodes - deeper_nodes - 1);
}

/*
    works for 2 degree chains
*/
void    add_edge_two_degree(sparsegraph *starting_graph, sparsegraph *weighted_graph, int current_node, size_t counter, size_t total_2_degree, int seen_nodes, int parent_node, int depth, int *discovered, int neighbor)
{
    int     new_node_index = seen_nodes - total_2_degree - 1;
    int     index = -1;

    weighted_graph->d[new_node_index] = starting_graph->d[neighbor] - 1;
    printf("\n\nnew degree = %d\n\n", weighted_graph->d[new_node_index]);
    while(weighted_graph->e[weighted_graph->v[new_node_index] + ++index] != -1);
    printf("\nwriting on %d index\n\n", weighted_graph->v[new_node_index] + index);
    weighted_graph->e[weighted_graph->v[new_node_index] + index] = new_node_index;
    weighted_graph->w[weighted_graph->v[new_node_index] + index] = counter;
}

int     check_graph(int *e, int elen)
{

}

void    add_edge(sparsegraph *starting_graph, sparsegraph *weighted_graph, int current_node, size_t counter, size_t total_2_degree, int seen_nodes, int parent_node, int depth, int *discovered, int neighbor, int *map)
{
    int from = get_mapped_node(current_node, map, seen_nodes, total_2_degree);
    int to = get_mapped_node(neighbor, map, seen_nodes, total_2_degree);
    int index = -1;

    while(++index < weighted_graph->d[from] && weighted_graph->e[weighted_graph->v[from] + index] != -1);
    if (index != weighted_graph->d[from])
    {
    weighted_graph->e[weighted_graph->v[from] + index] = to;
    weighted_graph->w[weighted_graph->v[from] + index] = counter;
    }
    index = -1;
    while(++index < weighted_graph->d[to] && weighted_graph->e[weighted_graph->v[to] + index] != -1);
    if (index != weighted_graph->d[to])
    {
        weighted_graph->e[weighted_graph->v[to] + index] = from;
        weighted_graph->w[weighted_graph->v[to] + index] = counter;
    }
}

void    add_node(sparsegraph *starting_graph, sparsegraph *weighted_graph, int current_node, size_t counter, size_t total_2_degree, int seen_nodes, int parent_node, int depth, int *discovered, int *map)
{
    int     index = -1;
    int     new_node_index = seen_nodes - total_2_degree - 1;
    int     new_parent_index = get_parent_index(discovered, weighted_graph->nv, depth, total_2_degree);

    get_mapped_node(new_node_index, map, seen_nodes, total_2_degree);
    printf("new_node_index = %d, seen_nodes = %d, total_2_degree = %d\n", new_node_index, seen_nodes, total_2_degree);
    printf("parent_node = %d\n", new_parent_index);
    weighted_graph->d[new_node_index] = starting_graph->d[current_node];
    if (new_node_index > 0) 
        weighted_graph->v[new_node_index] = weighted_graph->v[new_node_index - 1] + weighted_graph->d[new_node_index - 1];
    if (current_node == parent_node)
        return ;
    weighted_graph->e[weighted_graph->v[new_node_index]] = new_parent_index;
    weighted_graph->w[weighted_graph->v[new_node_index]] = counter;
    while(weighted_graph->e[weighted_graph->v[new_parent_index] + ++index] != -1);
    printf("\nwriting on %d index\n\n", weighted_graph->v[new_parent_index] + index);
    weighted_graph->e[weighted_graph->v[new_parent_index] + index] = new_node_index;
    weighted_graph->w[weighted_graph->v[new_parent_index] + index] = counter;
}

void convert_to_weighted(sparsegraph *starting_graph, sparsegraph *weighted_graph, int *discovered, int current_node, int parent_node, int depth, int closest_parent, int *map)
{
    static size_t seen_nodes;
    static size_t counter; //coutns 2 degree in curren  brench
    static size_t total_2_degree;

    seen_nodes++;
    printf("scoperto il nodo %d\n", current_node);
    if (starting_graph->d[current_node] == 2)
    {
        discovered[current_node] = -1;
        total_2_degree++;
        counter++;
    }
    else
    {
        discovered[current_node] = depth;
        add_node(starting_graph, weighted_graph, current_node, counter, total_2_degree, seen_nodes, parent_node, depth, discovered, map);
        counter = 0;
        depth++;
    }
    for (int i = 0; i < starting_graph->d[current_node]; i++)
    {
        if (!discovered[starting_graph->e[starting_graph->v[current_node] + i]])
        {
            if (starting_graph->d[current_node] != 2)
                parent_node = current_node;
            closest_parent = current_node;
            convert_to_weighted(starting_graph, weighted_graph, discovered, starting_graph->e[starting_graph->v[current_node] + i], parent_node, depth, closest_parent, map);
        }
        else if (counter && closest_parent != starting_graph->e[starting_graph->v[current_node] + i])
        {
            add_edge_two_degree(starting_graph, weighted_graph, current_node, counter, total_2_degree, seen_nodes, parent_node, depth, discovered, starting_graph->e[starting_graph->v[current_node] + i]);
            counter = 0;
        }
        else if (closest_parent != starting_graph->e[starting_graph->v[current_node] + i])
        {
            add_edge(starting_graph, weighted_graph, current_node, counter, total_2_degree, seen_nodes, parent_node, depth, discovered, starting_graph->e[starting_graph->v[current_node] + i], map);
        }
    }
}

void    start_search(sparsegraph* starting_graph, sparsegraph *weighted_graph)
{
    int *discovered;
    int starting_node = -1;
    int *map;
    discovered = (int *)calloc(starting_graph->nv, sizeof(int));
    map = (int *)calloc(starting_graph->nv, sizeof(int));

    for (int i = 0; i < starting_graph->nv; i++)
    {
        if (starting_graph->d[i] != 2)
        {
            starting_node = i;
            break;
        }
    }

    if (starting_node == -1){
        weighted_graph->nv = 1;
        weighted_graph->nde = 1;
        weighted_graph->d[0] = 1;                         
        weighted_graph->v[0] = 0;
        weighted_graph->e[0] = 0;                        
        weighted_graph->w[0] = starting_graph->nv - 1;
        weighted_graph->vlen = 1;
        weighted_graph->dlen = 1;
        weighted_graph->elen = 1;
        weighted_graph->wlen = 1;
        return;
    }

    printf("starting node = %d\n", starting_node);
    convert_to_weighted(starting_graph, weighted_graph, discovered, starting_node, starting_node, 1, starting_node, map);
    clean_up(weighted_graph);
}



int main(int argc, char *argv[])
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

    sparsegraph weighted_graph;
    SG_INIT(weighted_graph);
    SG_ALLOC(weighted_graph, g.nv, g.nde, "weighted_graph");
    weighted_graph.nv = g.nv;
    weighted_graph.nde = g.nde;
    weighted_graph.elen = g.elen;
    weighted_graph.vlen = g.vlen;
    weighted_graph.wlen = g.elen;
    printf("\ng.nv = %d,malloc size = %d\n", g.nv, sizeof(sg_weight) * weighted_graph.elen);
    weighted_graph.w = (sg_weight *)malloc(sizeof(sg_weight) * weighted_graph.elen);
    weighted_graph.v = (size_t *)malloc(sizeof(size_t) * weighted_graph.vlen);
    weighted_graph.e = (int *)malloc(sizeof(int) * weighted_graph.elen);
    for (int i = 0; i < weighted_graph.elen; i++)
    {
        weighted_graph.e[i] = -1;
        weighted_graph.w[i] = -1;
        if (i < g.vlen)
            weighted_graph.v[i] = -1;
    }
    weighted_graph.v[0] = 0;
    start_search(&g, &weighted_graph);
	printf("\nd =[");
    for (i=0; i<weighted_graph.dlen; i++) {
        printf("%d ", weighted_graph.d[i]);
    }
    printf("]\n");
    printf("\nv =[");
    for (i=0; i<weighted_graph.vlen; i++) {
        printf("%d ", weighted_graph.v[i]);
    }
    printf("]\n");
    printf("e =[");
    for (i=0; i<weighted_graph.elen; i++) {
        printf("%d ", weighted_graph.e[i]);
    }
    printf("]\n");
    printf("w =[");
    for (i=0; i<weighted_graph.wlen; i++) {
        printf("%d ", weighted_graph.w[i]);
    }
    printf("]\n");
}

