//
//  TracesAuxFuctions.c
//  
//
//  Created by Adolfo on 07/07/2020.
//

#include <stdio.h>


static boolean TargetCell_nuj(Candidate*, Partition*, int, TracesLevels*);
static boolean TargetCell_Super_WL2(Candidate*, Partition*, int, TracesLevels*);
static boolean TargetCell_WL2Neigh(Candidate*, Partition*, int, TracesLevels*);
static void Print_Indivs(Candidate*, int, boolean);
static void Print_return(int verb);
static void putgraphplus_sg(FILE*, sparsegraph*, int);
static void Print_WeightedGraph1(sparsegraph*, int, char[30]);
static void Print_WeightedGraph2(int n, char msg[30]);
static void PrintVect(int*, int, int, int);
static void Print2Vect(int*, int*, int, int, int, int);
static void Print_Vect(int*, int, int, int);
static int VerifyPerm(int*, int,int);
static boolean VerifyCand(Candidate*, int, int);
static void Print_Level_Indices();
static boolean Next_At_Level(TracesLevels*);
static void SetNextLevelIndex(TracesLevels*);
static void trie_dump(trie*);
static void searchtrie_dump(searchtrie*, int*);
static boolean VerifyId(int *p, int n);
static boolean VerifyPart(Partition*, int, int);
static void Aindividualise(int*,int*,int,int,int*,int*,int);
static void Print_Codelist(Candidate*);
static void Print_AllCodelists(int);
static void Print_LevelInfo(int);
static void CheckMarkers(int* ,int, int, int, char*);
static void Cand_dump(Candidate*);
static void RefCand_dump();


boolean TargetCell_nuj(Candidate *TargCand, Partition *Part, int n, int Lv) {
    int i, j, vtx, vtx_d, Lev, value;
    int *nghb;
    int sumcells;
    int TCell, TCSize, TCell1, TCSize1, loopstart, loopend, loopmiddle;
    TracesLevels *SpineLV;
    int loop1, loop2, loop3, lastsize;
    boolean divided;

    VERB_PRINT("TCNUJ",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }
    Lev = Lv+1;
    TCell = TCell1 = -1;
    TCSize = TCSize1 = 1;

    SETMARK(Markers,tv.mark)
    sumcells = 0;
    for (i=0; i<n; i += Part->cls[i]) {
        if (Part->cls[i] > TCSize1) {
            TCell1 = i;
            TCSize1 = Part->cls[i];
            vtx = TargCand->lab[i];
            vtx_d = TheGraph[vtx].d;
            nghb =  TheGraph[vtx].e;
            for (j=0; j<vtx_d; j++) {
                value = Part->inv[TargCand->invlab[nghb[j]]];
                if (Markers[value] != tv.mark) {
                    sumcells += Part->cls[value];
                    Markers[value] = tv.mark;
                }
            }
            if (vtx_d < sumcells) {
                if (Part->cls[i] > TCSize) {
                    TCell = i;
                    TCSize = Part->cls[i];
                }
            }
        }
    }

    if (i<n) {
        TCell = i;
        TCSize = Part->cls[i];
    } else {
        TCell = TCell1;
        TCSize = TCSize1;

    }

    if (TCell < 0) {
        return FALSE;
    }
    NewLevel(Lev);
    tv.tcell_lev = Lev;
    Levels[Lev]->tgtfrom = Lv;
    Levels[Lev]->tgtcell = TCell;
    Levels[Lev]->tgtsize = TCSize;
    Levels[Lev]->tgtend = Levels[Lev]->tgtcell + TCSize;
    Levels[Lev]->tgtpos = Levels[Lev]->tgtend - 1;

    if (Lv != Lev) {  // Lev-1??
        BreakSteps[Lev] = ++tv.brkstpcount;
        if (Levels[tv.to_lev]->liststart)
    }
    return TRUE;
}

boolean TargetCell_Super_WL2(Candidate *TargCand, Partition *Part, int n, int Lv) {
    int i, j, k, vtx, vtx_d, Lev, value;
    int *nghb;
    int numcells, refcode;
    int TCell, TCSize, TCell1, TCSize1, loopstart, loopend, loopmiddle;
    TracesLevels *SpineLV;
    int loop1, loop2, loop3, lastsize,maxcells;
    boolean divided;
    Candidate *ThisCand;
    Partition *ThisPart;

    ThisPart = NewPartition(n);
    ThisCand = NewCandidate(n, &GarbList, TRUE);

    VERB_PRINT("TCSWL2",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }

    //    DYNALLSTAT(int, lab1, lab1_sz);
    //    DYNALLSTAT(int, ptn1, ptn1_sz);
    //    DYNALLSTAT(int, breptn, breptn_sz);
    //    DYNALLOC1(int, lab1, lab1_sz, n, "stsreduce");
    //    DYNALLOC1(int, ptn1, ptn1_sz, n, "stsreduce");
    //    DYNALLOC1(int, breptn, breptn_sz, n, "stsreduce");
    Lev = Lv+1;
    TCell = TCell1 = -1;
    TCSize = TCSize1 = n;
    //    for (i=0; i<n; i++) {
    //        breptn[i] = 1;
    //    }
    //    for (i=Part->cls[0]; i<n; i+=Part->cls[i]) {
    //        breptn[i-1] = 0;
    //    }
    //    fprintf(outfile,"aaa\n");
    maxcells = 0;
    PrintPartition(TargCand->lab, Part->cls, n, labelorg, 0);
    j = 0;
    while (j<n) {
        fprintf(outfile,"CELL %d size %d\n",j,Part->cls[j]);
        if ((Part->cls[j] > 1) && (Part->cls[j] <= TCSize)) {
            for (i=j; i<j+Part->cls[j]; i++) {
                vtx = TargCand->lab[i];
                vtx_d = TheGraph[vtx].d;
                if (vtx_d) {
                    numcells = Part->cells;
                    CopyCand(ThisCand, TargCand, n, NULL, NULL);
                    CopyPart(ThisPart, Part, n);
                    Individualize(ThisPart, ThisCand, TargCand->lab[i], j);

                    tv.options->defaultptn = FALSE;
                    //            traces_refine_notrace(ThisCand, n, ThisPart, i);
                    PrintPartition(ThisCand->lab+j, ThisPart->cls, Part->cls[j], labelorg, 0);
                    traces_refine_notrace(ThisCand, n, ThisPart, j, 0);
                    fprintf(stdout,"%3d) cells: %d\n",TargCand->lab[i]+labelorg,ThisPart->cells);
                    if (i == j+Part->cls[j]-1) fprintf(outfile,"-----------------\n");
                    if ((ThisPart->cells > maxcells) || (Part->cls[j] <= TCSize)) {
                        maxcells = ThisPart->cells;
                        TCell=j;
                        TCSize=Part->cls[j];
                    }
                }
                //        if (storecells) perm[lab1[i]] = numcells;
                //            putptn(outfile,lab,ptn,0,0,n);
            }
            //            j = i;
        } //else {
        j += Part->cls[j];
        //  }
    }


    //    fprintf(outfile,"TCell is: %d (size %d)\n",TCell,TCSize);
    if (TCell < 0) {
        return FALSE;
    }
    NewLevel(Lev);
    tv.tcell_lev = Lev;
    Levels[Lev]->tgtfrom = Lv;
    Levels[Lev]->tgtcell = TCell;
    Levels[Lev]->tgtsize = TCSize;
    Levels[Lev]->tgtend = Levels[Lev]->tgtcell + TCSize;
    Levels[Lev]->tgtpos = Levels[Lev]->tgtend - 1;

//    TargetInfo[Lev].from = Lv;
//    TargetInfo[Lev].cell = TCell;
//    TargetInfo[Lev].size = TCSize;
//    TargetInfo[Lev].end = TCell + TCSize;
//    TargetInfo[Lev].pos = TargetInfo->end - 1;

    if (Lv != Lev) {  // Lev-1??
        BreakSteps[Lev] = ++tv.brkstpcount;
        if (Levels[tv.to_lev]->liststart) {  // ????
            if (!Levels[tv.to_lev]->liststart->firstsingcode) {
                Levels[tv.to_lev]->liststart->firstsingcode = Levels[tv.to_lev]->liststart->pathsingcode;
            }
        }
    }
    return TRUE;
}

boolean TargetCell_WL2Neigh(Candidate *TargCand, Partition *Part, int n, int Lv) {
    int i, j, k, vtx, vtx_d, Lev, value;
    int *nghb;
    int numcells, refcode;
    int TCell, TCSize, TCell1, TCSize1, loopstart, loopend, loopmiddle;
    TracesLevels *SpineLV;
    int loop1, loop2, loop3, lastsize,maxcells;
    boolean divided, has_sing_ngh;
    Candidate *ThisCand;
    Partition *ThisPart;

    ThisPart = NewPartition(n);
    ThisCand = NewCandidate(n, &GarbList, TRUE);

    VERB_PRINT("TCWL2N",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }

    //    DYNALLSTAT(int, lab1, lab1_sz);
    //    DYNALLSTAT(int, ptn1, ptn1_sz);
    //    DYNALLSTAT(int, breptn, breptn_sz);
    //    DYNALLOC1(int, lab1, lab1_sz, n, "stsreduce");
    //    DYNALLOC1(int, ptn1, ptn1_sz, n, "stsreduce");
    //    DYNALLOC1(int, breptn, breptn_sz, n, "stsreduce");
    Lev = Lv+1;
    TCell = TCell1 = -1;
    TCSize = TCSize1 = 1;
    //    for (i=0; i<n; i++) {
    //        breptn[i] = 1;
    //    }
    //    for (i=Part->cls[0]; i<n; i+=Part->cls[i]) {
    //        breptn[i-1] = 0;
    //    }
    //    fprintf(outfile,"aaa\n");

    maxcells = 0;
    //    PrintPartition(TargCand->lab, Part->cls, n, labelorg, 0);
    //    fprintf(outfile,"Singletons: ");
    //    for (i=0; i<n; i++) {
    //        if (Part->cls[i] == 1) {
    //            fprintf(outfile," %d",TargCand->lab[i]+labelorg);
    //        }
    //    }
    //    fprintf(outfile,"\n");

    for (i=0; i<n; i+=Part->cls[i]) {
        vtx = TargCand->lab[i];
        vtx_d = TheGraph[vtx].d;

        has_sing_ngh = FALSE;
        if (Lv) {
            //            PrintVect(TargCand->lab,i,i+Part->cls[i],labelorg);
            nghb = TheGraph[vtx].e;
            //            fprintf(outfile," %d ",vtx+labelorg);
            //            PrintVect(TheGraph[vtx].e,0,TheGraph[vtx].d,labelorg);
            for (j=0; j<vtx_d; j++) {
                //                fprintf(outfile,"(%d %d)",nghb[j],Part->cls[Part->inv[TargCand->invlab[nghb[j]]]]);
                if (Part->cls[Part->inv[TargCand->invlab[nghb[j]]]] == 1) {
                    has_sing_ngh = TRUE;
                    //                    fprintf(outfile,"[%d--%d]",vtx+labelorg,nghb[j]+labelorg);
                    break;
                }
            }
            //            fprintf(outfile,"\n");
        } else {
            has_sing_ngh = TRUE;
        }

        if ((Part->cls[i] > 1) && vtx_d && has_sing_ngh) {
            numcells = Part->cells;
            CopyCand(ThisCand, TargCand, n, NULL, NULL);
            CopyPart(ThisPart, Part, n);
            Individualize(ThisPart, ThisCand, TargCand->lab[i], i);

            tv.options->defaultptn = FALSE;
            //            traces_refine_notrace(ThisCand, n, ThisPart, i);
            traces_refine_notrace(ThisCand, n, ThisPart, i, 0);
            //        fprintf(stdout,"%3d) cells: %d\n",TargCand->lab[i]+labelorg,ThisPart->cells);
            //        if (ptn1[i] == 0) fprintf(outfile,"-----------------\n");
            if (ThisPart->cells>maxcells) {
                maxcells = ThisPart->cells;
                TCell=i;
                TCSize=Part->cls[i];
            }
        }
        //        if (storecells) perm[lab1[i]] = numcells;
        //            putptn(outfile,lab,ptn,0,0,n);
    }

    //    fprintf(outfile,"TCell is: %d (size %d)\n",TCell,TCSize);
    if (TCell < 0) {
        return FALSE;
    }
    NewLevel(Lev);
    tv.tcell_lev = Lev;
    Levels[Lev]->tgtfrom = Lv;
    Levels[Lev]->tgtcell = TCell;
    Levels[Lev]->tgtsize = TCSize;
    Levels[Lev]->tgtend = Levels[Lev]->tgtcell + TCSize;
    Levels[Lev]->tgtpos = Levels[Lev]->tgtend - 1;

//    TargetInfo[Lev].from = Lv;
//    TargetInfo[Lev].cell = TCell;
//    TargetInfo[Lev].size = TCSize;
//    TargetInfo[Lev].end = TCell + TCSize;
//    TargetInfo[Lev].pos = TargetInfo->end - 1;


    if (Lv != Lev) {  // Lev-1??
        BreakSteps[Lev] = ++tv.brkstpcount;
        if (Levels[tv.to_lev]->liststart) {  // ????
            if (!Levels[tv.to_lev]->liststart->firstsingcode) {
                Levels[tv.to_lev]->liststart->firstsingcode = Levels[tv.to_lev]->liststart->pathsingcode;
            }
        }
    }
    return TRUE;
}

void Print_Indivs(Candidate *Cand1, int k, boolean r) {
    int i;
    TracesLevels *Lev;
    
    Lev = FirstLevel;
    fprintf(outfile,"Cand(%d): [", Cand1->name);
    for (i=0; i<k; i++) {
        fprintf(outfile," %d",Cand1->lab[Lev->tgtpos]+labelorg);
        Lev = Lev->next;
    }
    fprintf(outfile," ]");
    if (r) fprintf(outfile,"\n");
}

void Print_return(int verb) {
    if (tv.options->verbosity >= verb) {
        fprintf(outfile, "\n");
    }
}

void putgraphplus_sg(FILE *f, sparsegraph *sg, int linelength)
{
    int i,n,curlen,slen;
    int *d,*e, *w;
    size_t *v,j;
    char s[60];
    
    n = sg->nv;
    SWG_VDE(sg,v,d,e,w);
    
    for (i = 0; i < n; ++i)
    {
        fprintf(f,"%3d : ",i+labelorg);
        curlen = 7;
        sortints(e+v[i],d[i]);
        for (j = v[i]; j < v[i]+d[i]; ++j)
        {
            if (sg->w) {
                if (sg->w[j] != 1) {
                    slen = itos(sg->w[j],s);
                    if (linelength > 0 && curlen + slen + 1 > linelength)
                    {
                        putstring(f,"\n  ");
                        curlen = 2;
                    }
                    PUTC(' ',f);
                    PUTC('w',f);
                    putstring(f,s);
                    curlen += slen + 3;
                }
            }
            
            slen = itos(e[j]+labelorg,s);
            if (linelength > 0 && curlen + slen + 1 > linelength)
            {
                putstring(f,"\n  ");
                curlen = 2;
            }
            PUTC(' ',f);
            putstring(f,s);
            curlen += slen + 1;
        }
        putstring(f,";\n");
    }
}

Print_WeightedGraph1(sparsegraph *g_arg, int n, char msg[30]) {
    int i, j;
    int *ngh1, *wgh1;
    
    printf("%s\n",msg);
    for (i=0; i<n; i++) {
        ngh1 = g_arg->e+g_arg->v[i];
        wgh1 = g_arg->w+g_arg->v[i];
        printf("%2d: ",i+labelorg);
        for (j=0; j<g_arg->d[i]; j++) {
            printf("%2d ",ngh1[j]);
            printf("(%d) ",wgh1[j]);
        }
        printf("\n");
    }
    printf("\n");
}

void Print_WeightedGraph2(int n, char msg[30]) {
    int i, j;
    int *ngh1;
    
    printf("%s\n",msg);
    for (i=0; i<n; i++) {
        ngh1 = TheGraph[i].e;
        printf("%2d: ",i+labelorg);
        for (j=0; j<TheGraph[i].d; j++) {
            printf("%2d ",ngh1[j]+labelorg);
        }
        printf(";\n");
    }
    printf("\n");
}

void PrintVect(int *v, int z, int n, int l) {
    int i;
    printf(" [");
    for (i = z; i<n; i++)
        printf(" %d", v[i]+l);
    printf(" ] ");
    return;
}

void Print2Vect(int *v, int *w, int z, int n, int l1, int l2) {
    int i;
    printf("[");
    for (i = z; i<n; i++)
        printf(" (%d %d)", v[i]+l1, w[i]+l2);
    printf(" ]\n");
    return;
}

void Print_Vect(int *v, int z, int n, int l) {
    int i;
    printf("[");
    for (i = z; i<n; i++)
        printf(" %2d", v[i]+l);
    printf(" ]\n");
    return;
}

boolean VerifyCand(Candidate *Cand, int n, int line) {
    int i, k;
    
    for (i=0; i<n; i++) {
        k=Cand->lab[i];
        if (Cand->invlab[k] != i) {
            printf("Cand->invlab wrong at %d (vtx: %d), line %d\n", i, k, line);
            Print_Vect(Cand->lab, 0, n, 0);
            Print_Vect(Cand->invlab, 0, n, 0);
            return FALSE;
        }
    }
    return TRUE;
}

int VerifyPerm(int *perm, int n,int where) {
    int i;
    
    memset(Markers, 0, n*sizeof(int));
    
    for (i=0; i<n; i++) {
        if ((perm[i] >= n) || (Markers[perm[i]])) {
            fprintf(stderr,"wrong permutation @ %d\n",where);
            Print_Vect(perm,0,i+1,labelorg);
        }
        Markers[perm[i]] = TRUE;
    }
    return TRUE;
}

void Print_Level_Indices () {
    TracesLevels *Level;
    
    Level = FirstLevel;
    fprintf(outfile,"conta: %8.0lf)  ", contacand+1);
    while (Level) {
        fprintf(outfile," %d",Level->index);
        Level = Level->next;
    }
    fprintf(outfile,"\n");
    contacand++;
    return;
}

boolean Next_At_Level(TracesLevels *Level) {
    TracesLevels *AuxLevel;
    
    AuxLevel = Level;
    while (AuxLevel != RootLevel) {
        if (AuxLevel->index < AuxLevel->tgtpos) {
            (AuxLevel->index)++;
            return TRUE;
        } else {
            AuxLevel->index = 0;
            AuxLevel = AuxLevel->prev;
        }
    }
    return FALSE;
}

void SetNextLevelIndex(TracesLevels *Level) {
    TracesLevels *AuxLevel;
    
    if (!Level) {
        return;
    }
    AuxLevel = Level;
    if (AuxLevel->index < AuxLevel->tgtpos) {
        AuxLevel->index++;
    } else {
        AuxLevel->index = 0;
        SetNextLevelIndex(AuxLevel->next);
    }
    return;
}

void  trie_dump(trie *t) {
    if (t->first_child == NULL) return;
    else {
        printf("( ");
        t = t->first_child;
        while (t) {
            printf("%d ",t->value);
            trie_dump(t);
            t = t->next_sibling;
        }
        printf(") ");
    }
}

void  searchtrie_dump(searchtrie *t, int *space) {
    int i;
    
    VERB_PRINT("ST_DUMP",3,FALSE);

    if (t->first_child == NULL) return;
    else {
        printf("(\n");
        (*space)++;
        for (i=0; i<(*space)*10; i++) {
            fprintf(outfile," ");
        }
        t = t->first_child;
        while (t) {
            fprintf(outfile,"\033[0;34m%d\033[0m [\033[1;31m%d\033[0m I%d L%d] ",t->name,t->vtx+labelorg,t->index,t->level);
            if (t->father) {
                fprintf(outfile,"[F%d] ",t->father->name);
            }
            if (t->goes_to) {
                printf("(>> %d) ",t->goes_to->name);
            }
            searchtrie_dump(t,space);
            t = t->next_sibling;
        }
        printf(")\n");
        (*space)--;
        for (i=0; i<(*space)*10; i++) {
            fprintf(outfile," ");
        }
    }
}

boolean VerifyId(int *p, int n) {
    int i, r;
    
    r = TRUE;
    for (i=0; i<n; i++) {
        if (p[i] != i) {
            printf("p[%d] = %d\n", i, p[i]);
            r = FALSE;
        }
    }
    return r;
}

boolean VerifyPart(Partition *Part, int start, int end) {
    int i,j;
    
    for (i=start; i<end; i+=Part->cls[i]) {
        if (Part->cls[i] == 0 || i>=end) {
            printf("WRONG cls\n");
            return FALSE;
        }
        for (j=0; j<Part->cls[i]; j++) {
            if (Part->inv[i+j] != i) {
                printf("WRONG inv\n");
                return FALSE;
            }
        }
    }
    printf("OK\n");
    return TRUE;
}

void Aindividualise(int *lab,int *ptn, int level,
               int v, int *pos, int *numcells, int n)
{
    int i,j;
    
    for (i = 0; i < n; ++i) if (lab[i] == v) break;
    for (j = i; j > 0 && ptn[j-1] > level; --j) {};
    
    *pos = j;
    if (ptn[j] <= level) return;   /* individual already */
    
    lab[i] = lab[j];
    lab[j] = v;
    ptn[j] = level;
    ++*numcells;
}

void Print_Codelist(Candidate *Cand) {
    Candidate *L;
    fprintf(outfile, "Code: %d; ",Cand->code);
    L = CodeArray[Cand->code].codFST;
    fprintf(outfile,"[ ");
    while (L) {
        fprintf(outfile,"\033[0;31m%d\033[0m (%d) > ",L->name,L->code);
        L = L->next_samecode;
    }
    fprintf(outfile,"] (end: %d)\n",CodeArray[Cand->code].codEND->name);
}

void Print_AllCodelists(int lev) {
    Candidate *L;
    int i;
    
    fprintf(outfile, "\nALLCODES\n");
    for (i=0; i<num_codes; i++) {
        if (CodeArray[i].codFST && (CodeArray[i].codFST->level >= lev)) {
            fprintf(outfile, "Code: %d; ",i);
            L = CodeArray[i].codFST;
            fprintf(outfile,"[ ");
            while (L) {
                fprintf(outfile,"\033[0;31m%d\033[0m (%d,%d) > ",L->name,L->code,L->level);
                L = L->next_samecode;
            }
            if (CodeArray[i].codEND)
                fprintf(outfile,"] (end: %d)\n",CodeArray[i].codEND->name);
            else fprintf(outfile,"]\n");
        }
    }
}

void Print_LevelInfo(int L) {
    TracesLevels *Level;
    
    Level = RootLevel;
    while (Level && Level->level != L) {
        Level = Level->next;
    }
    if (Level) {
        fprintf(outfile,"LevelInfo tgtcell: %d, size: %d, pos: %d, Lev: %d\n",
                Level->tgtcell, Level->tgtsize, Level->tgtpos, Level->level);
    }
}

void CheckMarkers(int* V,int n, int L, int mark, char* which) {
    int i;
    
    fprintf(outfile," ( %s",which);
    for (i=0; i<n; i++) {
        if (V[i] == mark) {
            fprintf(outfile," %d",i+labelorg);
        }
    }
    fprintf(outfile," )");
}

void Cand_dump(Candidate *Cand) {
    fprintf(outfile, "Name: %d\n", Cand->name);
    fprintf(outfile, "Code: %d\n", Cand->code);
    fprintf(outfile, "Doit: %d\n", Cand->do_it);
    fprintf(outfile, "Vetx: %d\n", Cand->vertex);
    fprintf(outfile, "Node: %d\n", Cand->stnode->name);
    fprintf(outfile, "Next: %d\n", Cand->next != NULL);
    fprintf(outfile, "Levl: %d", Cand->level);
    if (Cand->next_samecode) {
        fprintf(outfile, ",\nsamecode: %d", Cand->next_samecode->name);
    }
    if (Cand->stnode && Cand->stnode->father) {
        fprintf(outfile, ",\nFthr: %d", Cand->stnode->father->name);
    }
    fprintf(outfile,"\n\n");
}

void RefCand_dump() {
    int i;
    
    fprintf(outfile,"REFCAND_DUMP\n");
    for (i=0; i<=AutRoot->level; i++) {
            fprintf(outfile,"[%d] ",i);
         fprintf(outfile,"pos: %d, ", RefCand[i].pos);
         fprintf(outfile,"vtx: %d, ", RefCand[i].vtx+labelorg);
         fprintf(outfile,"orb: %d, ", RefCand[i].index);
         fprintf(outfile,"nde: %d\n", RefCand[i].node->name);
     }
    return;
}

