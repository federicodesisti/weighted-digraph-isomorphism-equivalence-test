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
            readgraph_sg(infile, &g, FALSE, FALSE, 0, n);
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
            fprintf(stderr, ">E dretodot: invalid command \"%c\"\n", s[0]);
            gt_abort(NULL);
        }
    }
    
    fclose(infile);
    
    /* da qui comincia il programma vero e proprio */
    putptn(outfile,lab,ptn,0,0,n);
    refine_tr(&g,lab,ptn,&inputcells,&refcode,&traces_opts);
    fprintf(stdout,"(refined) ");
    putptn(outfile,lab,ptn,0,0,n);
    
    for (i=0; i<n; i++) {
        fprintf(stdout,"%3d: ",i);
        for (j=0; j<g.d[i]; j++) {
            fprintf(stdout," %d",g.e[g.v[i]+j]);
        }
        fprintf(stdout,";\n");
    }
    
    exit(0);
}
