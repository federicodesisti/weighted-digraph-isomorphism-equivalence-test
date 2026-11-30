/* testlabelling.c version 1.2; B D McKay, August 2013 */

#define USAGE "testlabelling [-qu] [-n#] [-t#] [-T#] [infile [outfile]]"

#define HELPTEXT \
" Canonically label a file of graphs multiple times with random labeling\n\
\n\
-u  no output\n\
The defalt is sparse (s6) output of problematic graphs.\n\
\n\
-n#  Run the graph through sparse nauty this many times.\n\
-t#  Run the graph through Traces (group only) this many times.\n\
-T#  Run the graph through Traces (labelling) this many times.\n\
-a   Also test the automorphisms sent to userautomproc().\n\
The default is -n1 -t0 -T1.\n\
The input is randomly relabelled before each call.\n\
\n\
-S#  Set the random number seed (otherwise the clock is used)\n\
-o  Exit as soon as one problem is found\n\
\n\
All meaningful comparisons between the results are performed.\n\
Discrepancies are reported as \"nauty\", \"traces\" and \"Traces\".\n\
\n\
-q  suppress auxiliary information\n"

/*************************************************************************/

#include "gtools.h"
#include "traces.h"

static boolean badautom;
static sparsegraph *thisg;

/**************************************************************************/

static void
traces_userautom(int count, int *perm, int n)
{
    if (!isautom_sg((graph*)thisg,perm,FALSE,SETWORDSNEEDED(n),n))
        badautom = TRUE;
}

static void
nauty_userautom(int count, int *perm,
                int *orbits, int numorbits, int stabvertex, int n)
{
    if (!isautom_sg((graph*)thisg,perm,FALSE,SETWORDSNEEDED(n),n))
        badautom = TRUE;
}

static unsigned long
orbitscode(int *orb, int n)
/* Make a hash code from the size of orbits */
{
    DYNALLSTAT(int,count,count_sz);
    unsigned long code;
    int i;
    
    DYNALLOC1(int,count,count_sz,n,"count alloc");
    
    for (i = 0; i < n; ++i) count[i] = 0;
    for (i = 0; i < n; ++i) ++count[orb[i]];
    
    code = 0;
    for (i = 0; i < n; ++i)
        if (count[i] > 0) code += 1UL << (count[i] % 23);
    
    return code;
}

static boolean
comparesizes(double asz1, int asz2, double bsz1, int bsz2)
/* Compare two group sizes */
{
    double err;
    if (asz2 != bsz2) return FALSE;
    
    err = (asz1 > bsz1 ? asz1-bsz1 : bsz1-asz1);
    
    return err/asz1 < 1e-12;
}

/**************************************************************************/

int
main(int argc, char *argv[])
{
    sparsegraph g,gg,h1,h2;
    int m,n,codetype;
    int argnum,j,outcode;
    char *arg,sw,*fmt;
    boolean badargs;
    int numorbs,loops;
    unsigned long orbcode;
    boolean qswitch,Sswitch,oswitch,aswitch;
    boolean uswitch,nswitch,tswitch,Tswitch;
    int ncalls,tcalls,Tcalls;
    double t;
    long seed;
    char *infilename,*outfilename;
    FILE *infile,*outfile;
    nauty_counter nin,nbad;
    boolean ok;
    double gpsz1;
    int gpsz2;
    DEFAULTOPTIONS_TRACES(traces_opts);
    TracesStats traces_stats;
    DEFAULTOPTIONS_SPARSEGRAPH(nauty_opts);
    statsblk nauty_stats;
    int numcells;
#if MAXN
    int perm[MAXN],lab[MAXN],ptn[MAXN],orbits[MAXN];
#else
    DYNALLSTAT(int,perm,perm_sz);
    DYNALLSTAT(int,lab,lab_sz);
    DYNALLSTAT(int,ptn,ptn_sz);
    DYNALLSTAT(int,orbits,orbits_sz);
#endif
    
    HELP;
    
    nauty_check(WORDSIZE,1,1,NAUTYVERSIONID);
    SG_INIT(g);
    SG_INIT(gg);
    SG_INIT(h1);
    SG_INIT(h2);
    
    uswitch = qswitch = Tswitch = FALSE;
    Sswitch = nswitch = tswitch = FALSE;
    oswitch = aswitch = FALSE;
    ncalls = tcalls = Tcalls = 0;
    infilename = outfilename = NULL;
    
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
                SWBOOLEAN('u',uswitch)
                else SWBOOLEAN('q',qswitch)
                    else SWBOOLEAN('o',oswitch)
                        else SWBOOLEAN('a',aswitch)
                            else SWINT('n',nswitch,ncalls,"testlabelling -n")
                                else SWINT('t',tswitch,tcalls,"testlabelling -t")
                                    else SWINT('T',Tswitch,Tcalls,"testlabelling -T")
                                        else SWLONG('S',Sswitch,seed,"testlabelling -S")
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
    
    if (badargs || argnum > 2)
    {
        fprintf(stderr,">E Usage: %s\n",USAGE);
        exit(1);
    }
    
    if (!Sswitch) INITSEED;
    
    if (!qswitch)
    {
        fprintf(stderr,">A testlabelling -S%ld",seed);
        if (uswitch || nswitch || tswitch || Tswitch || oswitch || aswitch)
            fprintf(stderr," -");
        if (uswitch) fprintf(stderr,"u");
        if (oswitch) fprintf(stderr,"o");
        if (aswitch) fprintf(stderr,"a");
        if (nswitch) fprintf(stderr,"n%d",ncalls);
        if (tswitch) fprintf(stderr,"t%d",tcalls);
        if (Tswitch) fprintf(stderr,"T%d",Tcalls);
        if (argnum > 0) fprintf(stderr," %s",infilename);
        if (argnum > 1) fprintf(stderr," %s",outfilename);
        fprintf(stderr,"\n");
        fflush(stderr);
    }
    
    ran_init(seed);
    
    if (infilename && infilename[0] == '-') infilename = NULL;
    infile = opengraphfile(infilename,&codetype,FALSE,1);
    if (!infile) exit(1);
    if (!infilename) infilename = "stdin";
    
    if (!outfilename || outfilename[0] == '-')
    {
        outfilename = "stdout";
        outfile = stdout;
    }
    else if ((outfile = fopen(outfilename,"w")) == NULL)
    {
        fprintf(stderr,"Can't open output file %s\n",outfilename);
        gt_abort(NULL);
    }
    
    outcode = SPARSE6;
    
    if (!nswitch && !tswitch && !Tswitch) ncalls = Tcalls = 1;
    
    nin = nbad = 0;
    t = CPUTIME;
    
    while (TRUE)
    {
        if (read_sg_loops(infile,&g,&loops) == NULL) break;
        if (loops > 0)
            gt_abort(">E This program does not allow loops\n");
        n = g.nv;
        ++nin;
        fprintf(stderr,"%lu\r",nin);
        ok = TRUE;
#if !MAXN
        DYNALLOC1(int,perm,perm_sz,n,"testlabelling");
        DYNALLOC1(int,lab,lab_sz,n,"testlabelling");
        DYNALLOC1(int,ptn,ptn_sz,n,"testlabelling");
        DYNALLOC1(int,orbits,orbits_sz,n,"testlabelling");
#endif
        SG_ALLOC(gg,n,g.nde,"SG_ALLOC");
        
        for (j = 0; j < ncalls; ++j)
        {
            ranperm(perm,n);
            updatecan_sg((graph*)&g,(graph*)&gg,perm,0,SETWORDSNEEDED(n),n);
            nauty_opts.getcanon = TRUE;
            nauty_opts.schreier = TRUE;
            if (aswitch) nauty_opts.userautomproc = nauty_userautom;
            
            badautom = FALSE;
            thisg = &gg;
            sparsenauty(&gg,lab,ptn,orbits,&nauty_opts,&nauty_stats,
                        (j == 0 ? &h1 : &h2));
            
            if (j == 0)
            {
                numorbs = nauty_stats.numorbits;
                orbcode = orbitscode(orbits,n);
                gpsz1 = nauty_stats.grpsize1;
                gpsz2 = nauty_stats.grpsize2;
            }
            else
            {
                if (!aresame_sg(&h1,&h2))
                {
                    fprintf(stderr,">E Input " COUNTER_FMT
                            " (n=%d) nauty mislabel\n",nin,n);
                    ok = FALSE; j = ncalls;
                }
                if (nauty_stats.numorbits != numorbs
                    || orbitscode(orbits,n) != orbcode)
                {
                    fprintf(stderr,">E Input " COUNTER_FMT
                            " (n=%d) nauty orbits (%d,%d)\n",
                            nin,n,numorbs,nauty_stats.numorbits);
                    ok = FALSE; j = ncalls;
                }
                if (!comparesizes(gpsz1,gpsz2,
                                  nauty_stats.grpsize1,nauty_stats.grpsize2))
                {
                    fprintf(stderr,">E Input " COUNTER_FMT
                            " (n=%d) nauty group (",nin,n);
                    writegroupsize(stderr,gpsz1,gpsz2);
                    fprintf(stderr,",");
                    writegroupsize(stderr,
                                   nauty_stats.grpsize1,nauty_stats.grpsize2);
                    fprintf(stderr,")\n");
                    ok = FALSE; j = ncalls;
                }
            }
            
            if (badautom)
            {
                ok = FALSE; j = ncalls;
                fprintf(stderr,">E Input " COUNTER_FMT
                        " (n=%d) nauty bad automorphism\n",nin,n);
            }
        }
        
        if (!oswitch || ok)
            for (j = 0; j < Tcalls; ++j)
            {
                ranperm(perm,n);
                updatecan_sg((graph*)&g,(graph*)&gg,perm,0,SETWORDSNEEDED(n),n);
                traces_opts.getcanon = TRUE;
                traces_opts.writeautoms = FALSE;
                traces_opts.verbosity = 0;
                if (aswitch) traces_opts.userautomproc = traces_userautom;
                badautom = FALSE;
                thisg = &gg;

//                traces_opts.verbosity = 2;
//                fprintf(stdout,"Graph(canon)\n");
//                putgraph_sg(stdout,&gg,0);
 
//                traces_opts.strategy = 1;

                Traces(&gg,lab,ptn,orbits,&traces_opts,&traces_stats,
                       (j == 0 ? &h1 : &h2));

                if (ncalls > 0)
                {
                    if (traces_stats.numorbits != numorbs
                        || orbitscode(orbits,n) != orbcode)
                    {
                        fprintf(stderr,
                                ">E Input " COUNTER_FMT
                                " (n=%d) nauty-Traces orbitsA (%d,%d)\n",
                                nin,n,numorbs,traces_stats.numorbits);
                        ok = FALSE; j = Tcalls;
                    }
                    if (!comparesizes(gpsz1,gpsz2,
                                      traces_stats.grpsize1,traces_stats.grpsize2))
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) nauty-Traces groupA (",nin,n);
                        writegroupsize(stderr,gpsz1,gpsz2);
                        fprintf(stderr,",");
                        writegroupsize(stderr,
                                       traces_stats.grpsize1,traces_stats.grpsize2);
                        fprintf(stderr,")\n");
                        ok = FALSE; j = Tcalls;
                    }
                }
                if (j == 0)
                {
                    numorbs = traces_stats.numorbits;
                    orbcode = orbitscode(orbits,n);
                    gpsz1 = traces_stats.grpsize1;
                    gpsz2 = traces_stats.grpsize2;
                }
                else
                {
                    if (!aresame_sg(&h1,&h2))
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) Traces mislabel\n",nin,n);
                        ok = FALSE; j = Tcalls;
                    }
                    if (traces_stats.numorbits != numorbs
                        || orbitscode(orbits,n) != orbcode)
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) Traces orbitsB (%d,%d)\n",
                                nin,n,numorbs,traces_stats.numorbits);
                        ok = FALSE; j = Tcalls;
                    }
                    if (!comparesizes(gpsz1,gpsz2,
                                      traces_stats.grpsize1,traces_stats.grpsize2))
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) Traces groupB (",nin,n);
                        writegroupsize(stderr,gpsz1,gpsz2);
                        fprintf(stderr,",");
                        writegroupsize(stderr,
                                       traces_stats.grpsize1,traces_stats.grpsize2);
                        fprintf(stderr,")\n");
                        ok = FALSE; j = Tcalls;
                    }
                }
                
                if (badautom)
                {
                    ok = FALSE; j = Tcalls;
                    fprintf(stderr,">E Input " COUNTER_FMT
                            " (n=%d) Traces bad automorphism\n",nin,n);
                }
            }
        
        if (!oswitch || ok)
            for (j = 0; j < tcalls; ++j)
            {
                ranperm(perm,n);
                updatecan_sg((graph*)&g,(graph*)&gg,perm,0,SETWORDSNEEDED(n),n);
                traces_opts.getcanon = FALSE;
                traces_opts.writeautoms = FALSE;
                traces_opts.verbosity = 0;
                
//                traces_opts.verbosity = 2;
//                fprintf(stdout,"Graph(autom)\n");
//                putgraph_sg(stdout,&gg,0);

//                traces_opts.strategy = 1;

                if (aswitch) traces_opts.userautomproc = traces_userautom;
                badautom = FALSE;
                thisg = &gg;
                Traces(&gg,lab,ptn,orbits,&traces_opts,&traces_stats,
                       (j == 0 ? &h1 : &h2));
                if (ncalls + Tcalls > 0)
                {
                    if (traces_stats.numorbits != numorbs
                        || orbitscode(orbits,n) != orbcode)
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) %s-traces orbitsC (%d,%d)\n",
                                nin,n,(Tcalls==0?"nauty":"Traces"),
                                numorbs,traces_stats.numorbits);
                        ok = FALSE; j = tcalls;
                    }
                    if (!comparesizes(gpsz1,gpsz2,
                                      traces_stats.grpsize1,traces_stats.grpsize2))
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) %s-traces groupC (",
                                nin,n,(Tcalls==0?"nauty":"Traces"));
                        writegroupsize(stderr,gpsz1,gpsz2);
                        fprintf(stderr,",");
                        writegroupsize(stderr,
                                       traces_stats.grpsize1,traces_stats.grpsize2);
                        fprintf(stderr,")\n");
                        ok = FALSE; j = tcalls;
                    }
                }
                if (j == 0)
                {
                    numorbs = traces_stats.numorbits;
                    orbcode = orbitscode(orbits,n);
                    gpsz1 = traces_stats.grpsize1;
                    gpsz2 = traces_stats.grpsize2;
                }
                else
                {
                    if (traces_stats.numorbits != numorbs
                        || orbitscode(orbits,n) != orbcode)
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) traces orbitsD (%d,%d)\n",
                                nin,n,numorbs,traces_stats.numorbits);
                        putorbits(stderr,orbits,0,n);
                        ok = FALSE; j = tcalls;
                    }
                    if (!comparesizes(gpsz1,gpsz2,
                                      traces_stats.grpsize1,traces_stats.grpsize2))
                    {
                        fprintf(stderr,">E Input " COUNTER_FMT
                                " (n=%d) traces groupD (",nin,n);
                        writegroupsize(stderr,gpsz1,gpsz2);
                        fprintf(stderr,",");
                        writegroupsize(stderr,
                                       traces_stats.grpsize1,traces_stats.grpsize2);
                        fprintf(stderr,")\n");
                        ok = FALSE; j = tcalls;
                    }
                }
                
                if (badautom)
                {
                    ok = FALSE; j = tcalls;
                    fprintf(stderr,">E Input " COUNTER_FMT
                            " (n=%d) traces bad automorphism\n",nin,n);
                }
            }
        
        if (!ok) {
            ++nbad;
            fprintf(stderr,"Wrong graph\n");
            putgraph_sg(stderr,&gg,0);
        }
        if (!uswitch && !ok) { writes6_sg(outfile,&gg); fflush(outfile); }
        if (oswitch && !ok) break;
    }
    
    t = CPUTIME - t;
    
    if (nbad)
        fprintf(stderr,">E " COUNTER_FMT " erroneous graphs\n",nbad);
    else
        fprintf(stderr,">Y all tests passed\n");
    
    if (!qswitch)
        fprintf(stderr,
                ">Z  " COUNTER_FMT
                " graphs tested from %s to %s in %3.2f sec.\n",
                nin,infilename,outfilename,t);
    
    exit(0);
}
