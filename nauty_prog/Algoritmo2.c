//
//  traces_sub.c
//
//
//  Created by Adolfo Piperno on 05/12/15.
//
//

/* dretodot.c  version 1.0; B D McKay & A Piperno, Feb 2013. */

#define USAGE "traces_quotient"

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

/**************************************************************************/

#if MAXN
int lab[MAXN];
int ptn[MAXN];
int array0[MAXN];
int array1[MAXN];
int array2[MAXN];
int array3[MAXN];
#else
DYNALLSTAT(int, lab, lab_sz);
DYNALLSTAT(int, ptn, ptn_sz);
DYNALLSTAT(int, array0, array0_sz);
DYNALLSTAT(int, array1, array1_sz);
DYNALLSTAT(int, array2, array2_sz);
DYNALLSTAT(int, array3, array3_sz);
#endif

DEFAULTOPTIONS_TRACES(traces_opts);
TracesStats traces_stats;

void azzeraVett(int *vett, int len)
{
    for(int i=0; i<len; i++)
    {
        vett[i]=0;
    }
}

boolean confrontaArray(int len, int vett1[len], int vett2[len])
{
    for(int i=0; i<len; i++)
        {
            if(vett1[i]!=vett2[i])
                return FALSE;
        }
        return TRUE;
}

void azzeraColori(int colori[][2],int len)
{
    for(int i=0; i<len; i++)
    {
        colori[i][1]=0;
    }
}

int coloreDisp(int colori[][2], int len)
{
    for(int i=0; i< len; i++)
    {
        if(colori[i][1]==0)
            return i;
    }
    return colori[len-1][1];
}

void coloraGrafo(int glen,int grafo[glen][glen], int colori[][2], int clen)
{
    for(int i=0; i<glen; i++)
        {
            for(int j=i; j<glen; j++)
            {
                
                colori[grafo[i][j]][1]++;
            }
            
        }
}

void StampaGrafo(int glen,int grafo[glen][glen])
{
    for(int i=0; i<glen; i++)
        {
            for(int j=0; j<glen; j++)
            {
                printf("%d ", grafo[i][j]);
                
            }
            fprintf(stdout, "\n");
        }
}
void azzeraArchi(int Archi[][2], int alen)
{
    for(int i=0; i<alen; i++)
    {
        Archi[i][0]=-1;
        Archi[i][1]=-1;
    }
}

int contaArchi(int Archi[][2], int alen)
{
    int count=0;
    for(int i=0; i<alen; i++)
    {
        if(Archi[i][0]==-1)
            break;
        count++;
    }
    return count;
}

void aggiungiArchi(int Archi[][2], int alen, int i, int j)
{
    for(int k=0; k<alen;k++)
    {
        if(Archi[k][0]==-1)
        {
            Archi[k][0]=i;
            Archi[k][1]=j;
            break;
        }
    }
}

void riempiArray(int glen, int grafo[glen][glen],int *vett3,int i, int j)
{
    azzeraVett(vett3,glen*glen);
    if(i==j)
    {
        for(int k=i; k<glen; k++)
        {
            if(i!=k)
               vett3[grafo[i][k]]++;
        }
                
        for(int k=0; k<i; k++ )
        {
            if(i!=k)
                vett3[grafo[k][i]]++;
        }
    }
    else
    {
                
        for(int k=0; k<=i; k++)
        {
            vett3[grafo[k][i]]++;
        }
        
        for(int k=i+1; k<glen; k++)
        {
            if(k!=j)
                vett3[grafo[i][k]]++;
        }
                
        for(int k=0; k<=j; k++)
        {
            if(k!=i)
            {
                vett3[grafo[k][j]]++;
            }
        }
                
        for(int k=j+1;k<glen; k++)
        {
            vett3[grafo[j][k]]++;
        }
                
    }

    
            
}

boolean controlla(int glen, int grafo[glen][glen],int colori[][2], int clen)
{
    int count=0;
    int vett1 [glen*glen];
    int vett2 [glen*glen];
    for(int c=0; c<clen; c++)
    {
        if(colori[c][1]>0)
        {
            for(int i=0;i<glen; i++)
            {
                for(int j=i; j<glen;j++)
                {
                    if(grafo[i][j]==c)
                    {
                        if(count==0)
                        {
                            riempiArray(glen, grafo, vett1,i,j);
                            count++;
                                
                                
                        }
                            
                        else
                        {
                            riempiArray(glen, grafo, vett2,i,j);
                            if(confrontaArray(glen*glen,vett1,vett2)==FALSE)
                                return FALSE;
                                
                                
                        }
                    }
                }
            }
            count=0;
            azzeraVett(vett1, glen*glen);
            azzeraVett(vett2, glen*glen);
            }
        }
        return TRUE;
    }


int
main(int argc, char *argv[])
{
    int i, j, k;
    int m, n, c;
    int numcells;
//    int numcells, numcells, lastcell, cellnum, prevcellnum, numsings, prevnumcells;
    int argnum, initorg, refcode;
    char *arg, sw;
    boolean badargs;
    boolean sswitch;
    char *infilename, *outfilename;
    FILE *infile, *outfile;
    char s[10];
    sparsegraph g, canong;
    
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
            DYNALLOC2(int, lab, lab_sz, n, m, "traces_sub");
            DYNALLOC2(int, ptn, ptn_sz, n, m, "traces_sub");
            DYNALLOC2(int, array0, array0_sz, n, m, "traces_sub");
            DYNALLOC2(int, array1, array1_sz, n, m, "traces_sub");
            DYNALLOC2(int, array2, array2_sz, n, m, "traces_sub");
            DYNALLOC2(int, array3, array3_sz, n, m, "traces_sub");
#endif
            
            for (i=0; i<n; i++) {
                lab[i] = i;
                ptn[i] = 1;
            }
            ptn[n-1] = 0;
            numcells = 1;
            SG_INIT(g);
            SG_INIT(canong);
            readgraph_sg(infile, &g, FALSE, FALSE, 0, n);
        }
        else if (s[0] == 'f') {
            readptn(infile, lab, ptn, &numcells, FALSE, n);
            if (numcells > 1) {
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
    
    int dlen=g.dlen;
    int clen=dlen*dlen;
    int alen=dlen*dlen;
    int vlen=dlen*dlen;

    int grafo[g.dlen][g.dlen];    
    int colori[clen][2];
    int Archi[alen][2];
    int vett1[vlen];
    int vett2[vlen];

    

    // Inizializza la matrice
    for (int i = 0; i < g.dlen; i++)
    {
        for (int j = 0; j < g.dlen; j++)
        {
            grafo[i][j]=1;
        }
    }

    // Inserisci grafo nella matrice
    for (int i = 0; i < g.dlen; i++)
    {
        for(int j=g.v[i]; j<g.v[i]+g.d[i]; j++)
        {
            grafo[i][g.e[j]]=0;
            if(i==g.e[j])
            {
                grafo[i][g.e[j]]=2;
            }

        }
    }


    // Stampa Matrice
    /*
    for(int i=0; i<dlen; i++)
    {
        for(int j=0; j<dlen; j++)
        {
            printf("%d ",grafo[i][j]);
        }
        fprintf(stdout, "\n");
    }
    */

    // Inizializza matrice colori
    for(int i=0; i<clen; i++)
    {
        colori[i][0]=i;
        colori[i][1]=0;
    }

    // Inizializza matrice Archi
    for(int i=0; i<alen; i++)
    {
        Archi[i][0]=-1;
        Archi[i][0]=-1;
    }
    coloraGrafo(dlen, grafo, colori,clen);

    int count=0;

    while(!controlla( dlen, grafo,colori, clen))
    {

        for(int c=0; c<clen; c++)
        {

            if(colori[c][1]>0)
            {
                for(int i=0; i<dlen; i++)
                {
                    for(int j=i; j<dlen; j++)
                    {
                        if(grafo[i][j]==c)
                        {
                            if(count==0)
                            {
                                Archi[0][0]=i;
                                Archi[0][1]=j;
                                count++;
                                riempiArray(dlen, grafo,vett1,i,j);
                            }
                            else
                            {
                                riempiArray(dlen, grafo,vett2,i,j);
                                
                                if(confrontaArray(vlen,vett1, vett2))
                                {
                                    aggiungiArchi(Archi, alen,  i,  j);
                                }
                            }
                        }
                            
                    }
                }
                    
                    
                        
            }
            count=0;
            int nA1= contaArchi(Archi, alen);
            if(nA1 < colori[c][1])
            {
                int newC =coloreDisp(colori, clen);
                int nArchi=contaArchi(Archi, alen);
                    
                for(int z=0; z<nArchi; z++)
                {
                    grafo[Archi[z][0]][Archi[z][1]]=newC;
                }
            }
            azzeraArchi(Archi, alen);
            azzeraVett(vett1, vlen);
            azzeraVett(vett2, vlen);
            azzeraColori(colori,clen);
            coloraGrafo(dlen, grafo, colori,clen);
            }
    }


    
    /*fprintf(stdout, "Grafo dopo Raffinamento:" );
    fprintf(stdout, "\n");
    for(int i=0; i<dlen; i++)
    {
        for(int j=0; j<dlen; j++)
        {
            printf("%d ",grafo[i][j]);
        }
        fprintf(stdout, "\n");
    }
    fprintf(stdout, "\n" );
    */
    
    fprintf(stdout, "\n" );
    fprintf(stdout, "Partizione Raffinata:" );
    fprintf(stdout, "\n" );
    fprintf(stdout, "[" );
    for(int c=0; c<clen; c++)
    {
        if(colori[c][1]>0)
        {
            for(int i=0; i<dlen; i++ )
            {
                for(int j=i; j<dlen; j++)
                {
                    if(grafo[i][j]==c)
                        printf("(%d,%d) ",i,j);
                }
            }
            if(c==clen-1 || colori[c+1][1]==0)
                fprintf(stdout, "]" );
            else
                fprintf(stdout, "|" );
        }

    }

    fprintf(stdout, "\n");
    exit(0);
}
