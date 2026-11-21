
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                             *
 * This is the main file for traces() version 2.2, which is included into      *
 *   nauty() version 2.7.                                                      *
 *                                                                             *
 *   nauty is Copyright (1984-2020) Brendan McKay.  All rights reserved.       *
 *   Traces is Copyright Adolfo Piperno, 2008-2020.  All rights reserved.      *
 *   See the file COPYRIGHT for the details of the software license.           *
 *                                                                             *
 *   CHANGE HISTORY                                                            *
 *       28-Dec-12 : final changes for version 2.0                             *
 *       20-Jan-13 : add code for ^C catching in Traces                        *
 *       29-Mar-13 : bug correction in automorphism mode                       *
 *       02-Apr-13 : add preprocessing                                         *
 *       21-May-13 : bug correction (coloured lists)                           *
 *       29-Jun-13 : bug correction (coloured lists and cycles)                *
 *       07-Dec-13 : bug correction in automorphism mode (wrong group size     *
 *                   due to randomness in Schreier-Sims orbit computation)     *
 *                   bug correction (discrete initial partition)               *
 *       15-Feb-14 : CPUDEFS removed (already declared in gtools.h)            *
 *       01-Sep-15 : add weighted edges (not active)                           *
 *       28-Jan-16 : version ready for nauty and Traces v.2.6 distribution     *
 *       12-Jul-16 : bug correction (reaching degree 2 vertices)               *
 *       06-Jul-20 : final changes for version 2.0                             *
 *                                                                             *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */


#include "traces.h"
#include <math.h>

#ifdef NAUTY_IN_MAGMA
#include "cleanup.e"
#endif

#define SORT_OF_SORT 1
#define SORT_TYPE1 int
#define SORT_NAME sortints
#include "sorttemplates.c"

#define SORT_OF_SORT 2
#define SORT_NAME sort2ints
#define SORT_TYPE1 int
#define SORT_TYPE2 int
#include "sorttemplates.c"

typedef struct weightwhere {
    int weight;
    int *ref;
} weightwhere;

#define SORT_OF_SORT 2
#define SORT_NAME sortweights
#undef SORT_TYPE2
#define SORT_TYPE1 int
#define SORT_TYPE2 weightwhere
#include "sorttemplates.c"

#define NAUTY_ABORTED (-11)
#define NAUTY_KILLED (-12)

typedef struct Candidate {
    boolean sortedlab;
    int *invlab;
    int *lab;
    int code;
    unsigned int singcode;
    unsigned int refcode;
    int do_it;
    int level;
    int name;
    int keptname;
    int vertex;
    struct Candidate *next;
    struct Candidate *next_samecode;
    struct Candidate *next_samesingcode;
    struct searchtrie *stnode;
} Candidate;

typedef struct Partition {
    int *cls;
    int *inv;
    int cells;
    int code;
    unsigned int refcode;
} Partition;

typedef struct trielist {
    struct searchtrie *triearray;
    struct trielist *prev;
    struct trielist *next;
} trielist;

typedef struct TracesLevels {
    int level;
    Candidate *liststart;
    Candidate *listend;
    Partition *part;
    int indvtx;
    int listcounter;
    int tgtcell;
    int tgtend;
    int tgtpos;
    int tgtsize;
    int singend;
    int singstart;
    int updates;
    int trace_info;
    int longtrace_end;
    int longtrace_expath_end;
    int index;
    int first_expath_lgh;
    int short_expath_lgh;
    unsigned long keptcounter;
    unsigned long levelcounter;
    unsigned int singcode;
    struct TracesLevels *tgtfrom;
    struct TracesLevels *next;
    struct TracesLevels *prev;
} TracesLevels;

typedef struct trie {
    int value;
    struct trie *first_child;
    struct trie *next_sibling;
} trie;

typedef struct TargetType {
    int cell;
    int end;
    int from;
    int pos;
    int size;
} TargetType;

typedef struct RefCandInfo {
    struct searchtrie *node;
    int vtx;
    int pos;
    int index;
    int *orbs;
} RefCandInfo;

typedef struct searchtrie {
    int index;
    int name;
    int vtx;
    int level;
    struct searchtrie *father;
    struct searchtrie *first_child;
    struct searchtrie *last_child;
    struct searchtrie *next_sibling;
    struct searchtrie *goes_to;
} searchtrie;

typedef struct pair {
    int arg;
    int val;
} pair;

typedef struct grph_strct {
    int *e;
    int *w;
    int d;
    boolean one;
} grph_strct;

typedef struct ExpPathInfo {
    int code;
    int cell;
    int info;
} ExpPathInfo;

typedef struct TracesVars {
    char digstring[25];
    int answ;
    int augmented_cells;
    int brkstpcount;
    int *cctcell;
    int compstage;
    int *currorbit;
    int *NextLev_orbit;
    int *orbits;
    int digits;
    int exitname;
    int indiv_count;
    int linelgth;
    int maxdeg;
    int mindeg;
    int name;
    int keptname;
    int newindex;
    int nfix;
    int finalnumcells;
    int permInd;
    int preprocessed;
    int samepref;
    int strienext;
    int trienext;
    int triepos;
    searchtrie *gotonode;
    searchtrie *newgotonode;
    trielist *strielist;
    TracesOptions *options;
    TracesStats *stats;
    sparsegraph *graph, *graph1;
    sparsegraph *cangraph;
    sparsegraph *input_graph;
    /* Levels */
    int expath_lev;
    int firstpath_lev;
    int group_lev;
    int tcell_lev;
    int to_lev;
    /* Markers */
    int autmark;
    int mark;
    int treemark;
    int markcell1;
    int markcell2;
    int stackmark;
    int ref_order;
    int explev_done;
    /* TargetCell_Ngh */
    int cell_ngh;
} TracesVars;

typedef struct TracesVerbCounters {
    double autchk;
    double expaths;
    double schreier1;
    double schreier2;
    double schreier3;
    int conta0;
    int conta1;
    int conta2;
    int conta3;
    int conta4;
    int conta5;
    int conta6;
    int conta7;
    int contatc;
    int specialgens;
} TracesVerbCounters;

typedef struct TracesInfo {
    boolean use_trace;
    boolean use_checkmatching;
    boolean build_autom;
    boolean deg_one;
    boolean first_matching;
    boolean identitygroup;
    boolean minimalinorbits;
    boolean regular;
    boolean thegraphisparse;
    boolean thegrouphaschanged;
    boolean useTempOrbits1;
    boolean useTempOrbits2;
    boolean cand_found;
} TracesInfo;

typedef struct Codes {
    Candidate *codFST;
    Candidate *codEND;
    Candidate *frsFST;
    Candidate *frsEND;
    Candidate *sinFST;
    Candidate *sinEND;
} Codes;

static boolean Trace_Check(int*, int*, int, int*, int, boolean*);
static int  traces_classify_vertices (int, int*, int*, Candidate*, Partition*, int*);
static int  Traces_refine(Candidate*, Partition*, int, int, int, int, int, boolean, int, boolean);
static void Add_to_nextlevel (Candidate*, int);
static void AddCodes_to_nextlevel (Candidate*);
static boolean Adjust_not_minimal_in_orbits(Candidate*, int, int);
static int given_gens(sparsegraph*, permnode*, int*, boolean);
static struct Partition* NewPartition(int);
static struct Candidate* NewCandidate(int, Candidate**, int);
static struct TracesLevels* NewLevel(TracesLevels*, int, int);
static void Free_Level(TracesLevels*);
static int FreeList(Candidate*, int);
static int FixBase(int*, Candidate*, int, int);
static boolean FixedBase(int*, Candidate*, int, int);
static void factorial(double*, int*, int);
static void factorial2(double*, int*, int);
static int CheckForAutomorphisms(Candidate*, Candidate*, int, int, Partition*);
static int CheckForAutomorphisms2(Candidate*, int, int, Partition*);
static int CheckForMatching(Candidate*, Candidate*, Partition*, int, int);
static void Index_update(Candidate*, searchtrie*, int);
static void Individualize(Partition*, Candidate*, int, int, int);
static boolean TreeFyTwo(int, Candidate*, Candidate*, Partition*, int);
static int ExperimentalStep(Partition*, Candidate*, int, int, int, int);
static boolean TargetCell(sparsegraph*,Candidate*, Partition*, int, int, TracesLevels*);
static boolean TargetCell_Ngh(sparsegraph*,Candidate*, Partition*, int, int, TracesLevels*);
static boolean TargetCell_WL2(sparsegraph*,Candidate*, Partition*, int, int, TracesLevels*);
static boolean TargetCell_WL2_Plus(sparsegraph*,Candidate*, Partition*, int, int, TracesLevels*);
static boolean Check_whole_group(int);
static void CopyCand(Candidate*, Candidate*, int, int*, int*);
static void CopyPart(Partition*, Partition*, int);
static struct trie* trie_new(int);
static struct trie* trie_make(trie*, int, int);
static struct trie* trie_comp(trie*, int);
static void trie_class(trie*, int*);
static void RemoveFromLevel(int);
static int CompStage(sparsegraph*, Partition*, Partition*, Candidate*, Candidate*, int, int);
static int CompStage1(sparsegraph*, Partition*, Partition*, Candidate*, Candidate*, int, int);
static int CompStage2(sparsegraph*, Partition*, Partition*, Candidate*, Candidate*, int, int);
static void grouporderplus(sparsegraph*, Candidate*, Partition*, permnode**, double*, int*, int);
static int Prefix_Cand(Candidate*, int);
static TracesLevels* Prefix_Fix(Candidate*, int*, int);
static boolean findperm(permnode*, int*, int);
static int spinelementorbsize(int*, int*, int, int);
static trielist* searchtrie_new(int);
static searchtrie* searchtrie_make(int, int, int, searchtrie*, int);
static boolean lookup(searchtrie*);
static int* findcurrorbits(schreier*, int);
static int Preprocess(sparsegraph*, permnode**, Candidate*, int, Partition*);
static void MakeTree(int, int, sparsegraph*, int, boolean);
static void MakeCanTree(int, sparsegraph*, int, Candidate*, Partition*);
static int maxint(int, int);
static int minint(int, int);
static void orbjoin_sp_perm(int*, int*, int*, int, int*);
static void orbjoin_sp_pair(int*, int*, int, int, int, int*);
static boolean isautom_swg(graph*, int*, boolean, int, int);
static boolean isautom_swg_pair(graph*, int*, boolean, int, int);
static void ResetAutom(int, int);
static void PrintPartition(int*, int*, int, int, boolean, boolean, boolean);
static void Place(int, Candidate*, Partition*, boolean);
static int NonSingDeg(int, Candidate*, Partition*);
static int NonSingDegPlus1(Candidate*, Partition*, int);
static void NonSingDegPlus2(Candidate*, Partition*, int);
static void Edge_Delete(int, int, Candidate*);
static int FirstNeighbour(int, Candidate*, Partition*, int*, int, int*, int);
static int NextNeighbour(int, Candidate*, Partition*, int*, int, int*, int);
static void copy_sg_structure(sparsegraph*, sparsegraph*);
static void WeightCodes(int, size_t);
static void MakeDiscrete(Partition*, int);
static void Complete(sparsegraph*, Candidate*, Partition*, int, double*, int*,permnode**, int);
static void Allocate_Traces_Structures(int);
static void Allocate_Refine_Structures(int);
static void Allocate_Preproc_Structures(int);
static void Initialize_Traces_Variables(TracesOptions*, TracesStats*, int*, sparsegraph*, sparsegraph*, int);
static void Initialize_Traces_Statistics (TracesStats*, int);
static void Initialize_Traces_Time_Variables();
static void Initialize_Level_Structure (Candidate*, Partition*, int);
static int trie_classify(int);
static int Check_degree_one(sparsegraph*, Candidate*, Partition*, int);
static const unsigned int fuzz1[] = {037541, 061532, 005257, 026416};
static const unsigned int fuzz2[] = {006532, 070236, 035523, 062437};
static void Select_from_CStack(int*, int, int);
static void Sort_target_cell(Candidate*);
static void Free_Part(Partition*);
static void Free_Cand(Candidate*);
static void Schreier_Use(Candidate*, int);
static void Order_Cell(Candidate*, Partition*, int);
static void Discretize(Candidate*, Partition*, int);
static void updatecan_traces(sparsegraph*, sparsegraph*, int*, int*, int, boolean);
static int comparelab_traces(sparsegraph*, int*, int*, int*, int*, int*);

/***** PRINTING FUNCTIONS *****/
static int Digits(int);
static void Print_Index(searchtrie*, int);
static void Print_Level(TracesLevels, int, int);
static void Print_Line(int, char*, boolean);
static void Print_Candidate(Candidate*, Candidate*, int, int, int*, int);
static void Print_Skipped(Candidate*);
static void Print_Refine(Candidate*);
static void Update_linelength(void);
static void PrintNestedVects(int*, int*, int, int, int);
static void Print_Indivs(Candidate*, int, boolean);
static void PrintVect(int*, int, int, int, boolean);
static void Print2Vect(int*, int*, int, int, int, boolean);
/***** DEBUGGING FUNCTIONS *****/
static void Levels_dump(int, boolean);
static void UpdateLabInv(Candidate*, int, int);
static void ExitFromCompstage(Candidate*, Candidate*, int, int);
static void SetOrbitSizes(int*, int*, int);
static int FindOrbitSize(int*, int, int);
static searchtrie* Find_Node(searchtrie*, int);


#define FUZZ1(x) ((x) ^ fuzz1[(x)&3])
#define FUZZ2(x) ((x) ^ fuzz2[(x)&3])

#define MASHCOMM(l, i) ((l) + FUZZ1(i))
#define MASHNONCOMM(l, i) (FUZZ2(l) + (i))
#define MASH(l, i) ((((l) ^ 065435) + (i)) & 077777)
#define MASH1(l, i) ((l + (i*i)) & 077777)
#define CLEANUP(l) ((int)((l) % 0x7FFF))
#define CLEANUP_CODES(l) ((int)((l) % num_codes))
#define SS(n, sing, plur)  (n), ((n) == 1?(sing):(plur))

#define SETMARK(Arr, Mrk) if (Mrk > (NAUTY_INFINITY-2)) { memset(Arr, 0, n*sizeof(int)); Mrk = 0; } Mrk++;

#define SET2MARKS(Arr1, Arr2, Mrk) if (Mrk > (NAUTY_INFINITY-2)) \
{ memset(Arr1, 0, n*sizeof(int)); memset(Arr2, 0, n*sizeof(int)); Mrk = 0; } Mrk++;

#define VERBOSITY(v) if (tv.options->verbosity >= v)
#define VERBOSITY_IS(v) if (tv.options->verbosity == v)
#define H_VERBOSITY if (tv.options->hidden_verbosity)

#define VERB_PRINT(V,Verb,R) if (tv.options->verbosity >= Verb) { \
fprintf(outfile,"\033[0;32m%s\033[0m ",V); \
if (R) fprintf(outfile,"\n"); }

#define WHICH_KIND1(v) if (which_kind == v)
#define WHICH_KIND2(v1,v2) if ((which_kind == v1) || (which_kind == v2))
#define WHICH_KIND3(v1,v2,v3) if ((which_kind == v1) || (which_kind == v2) || (which_kind == v3))

#define SPECIALGENERATORS { if (tv.options->generators) addpermutation(ring, AUTPERM, n); \
tv.stats->numgenerators++; \
tvc.specialgens++; \
if (tv.options->writeautoms) { \
fprintf(outfile, "Gen #%d: ", tv.stats->numgenerators); \
writeperm(outfile, AUTPERM, tv.options->cartesian, tv.options->linelength, n); \
} \
if (tv.options->userautomproc) { \
(*tv.options->userautomproc)(tv.stats->numgenerators, AUTPERM, n); \
} }

#define SETPAIRS(A, V) { if (A != V) { \
PrmPairs[tv.permInd].arg = A; \
PrmPairs[tv.permInd].val = V; \
tv.permInd++; \
} }

#define SETPAIRSAUT(A, V) { if ((A != V) && (AUTPERM[A] != V)) { \
AUTPERM[A] = V; \
PrmPairs[tv.permInd].arg = A; \
PrmPairs[tv.permInd].val = V; \
tv.permInd++; \
} }

#define SETPAIRSAUTANDTREE(arg, val) { \
if (ti.build_autom) { SETPAIRSAUT(arg, val) } \
if (arg != val) orbjoin_sp_pair(tv.orbits, OrbList, n, arg, val, &tv.stats->numorbits); \
MakeTree(arg, val, sg_orig, n, FALSE); }

#define SETPAIRSAUTANDTREE_PREPROC(arg, val) \
if (ti.build_autom) SETPAIRSAUT(arg, val) \
if (arg != val) \
orbjoin_sp_pair(tv.orbits, OrbList, n, arg, val, &tv.stats->numorbits); \
MakeTree(arg, val, sg, n, FALSE); \

#define LEVEL_STATS_INIT { \
NextLevel->updates = 1; \
NextLevel->keptcounter = 1; \
NextLevel->listcounter = 1; \
}

#define LEVEL_STATS_UPDATE { \
NextLevel->updates++; \
NextLevel->keptcounter = 1; \
NextLevel->listcounter = 1; \
}

/* data decls. for CPUTIME */
#ifdef CPUDEFS
CPUDEFS
#endif

#define VERB_TIME_MINUS(verb,var) if (tv.options->verbosity >= verb) var -= clock();
#define VERB_TIME_PLUS(verb,var) if (tv.options->verbosity >= verb) var += clock();

/* Free all structures */
#define FREE_ALL { \
if (tv.options->generators) { \
deleteunmarked(&gensB); \
*tv.options->generators = gensB; \
freeschreier(&gpB, NULL); \
} \
else { \
freeschreier(&gpB, &gensB); \
schreier_freedyn(); \
} \
\
while (STStart) { \
STAux = STStart; \
free(STAux->triearray); \
STStart = STStart->next; \
free(STAux); \
} \
\
AuxLevel = RootLevel; \
while (AuxLevel) { \
if (AuxLevel->liststart) { \
tv.stats->peaknodes += FreeList(AuxLevel->liststart, TRUE); \
AuxLevel->liststart = AuxLevel->listend = NULL; \
} \
AuxLevel = AuxLevel->next; \
} \
\
if (GarbList) { \
tv.stats->peaknodes += FreeList(GarbList, FALSE); \
} \
\
if (NextCand) { \
Free_Cand(NextCand); \
} \
if (NextPart) { \
Free_Part(NextPart); \
} \
\
Free_Level(RootLevel); \
\
CurrCand = GarbList = NULL; \
if (tv.graph != g_arg) { \
SG_FREE(read_graph); \
} \
traces_grouporder_freedyn(); \
\
} \

#if !MAXN
DYNALLSTAT(int, AUTPERM, AUTPERM_sz);
DYNALLSTAT(int, BreakSteps, BreakSteps_sz);
DYNALLSTAT(int, CStack, CStack_sz);
DYNALLSTAT(int, CurrOrbSize, CurrOrbSize_sz);
DYNALLSTAT(boolean, Diff, Diff_sz);
DYNALLSTAT(boolean, Factorials, Factorials_sz);
DYNALLSTAT(int, fix, fix_sz);
DYNALLSTAT(int, IDENTITY_PERM, IDENTITY_PERM_sz);
DYNALLSTAT(int, Markers, Markers_sz);
DYNALLSTAT(int, TreeMarkers, TreeMarkers_sz);
DYNALLSTAT(int, AutMarkers, AutMarkers_sz);
DYNALLSTAT(int, MarkHitVtx, MarkHitVtx_sz);
DYNALLSTAT(int, MultRefCells, MultRefCells_sz);
DYNALLSTAT(int, NghCounts, NghCounts_sz);
DYNALLSTAT(int, OrbSize, OrbSize_sz);
DYNALLSTAT(int, OrbList, OrbList_sz);
DYNALLSTAT(pair, PrmPairs, PrmPairs_sz);
DYNALLSTAT(int, TempOrbList, TempOrbList_sz);
DYNALLSTAT(int, RefCells, RefCells_sz);
DYNALLSTAT(searchtrie*, RefPath, RefPath_sz);
DYNALLSTAT(RefCandInfo, RefCand, RefCand_sz);
DYNALLSTAT(int, Singletons, Singletons_sz);
DYNALLSTAT(int, SplCls, SplCls_sz);
DYNALLSTAT(int, SplCnt, SplCnt_sz);
DYNALLSTAT(int, SplPos, SplPos_sz);
DYNALLSTAT(int, StackMarkers, StackMarkers_sz);
DYNALLSTAT(int, TheLongTrace, TheLongTrace_sz);
DYNALLSTAT(int, TEMPLAB, TEMPLAB_sz);
DYNALLSTAT(int, TEMPINVLAB, TEMPINVLAB_sz);
DYNALLSTAT(int, WeightsSeq, WeightsSeq_sz);
DYNALLSTAT(Codes, CodeArray, CodeArray_sz);
DYNALLSTAT(int, Work_Array, Work_Array_sz);
DYNALLSTAT(int, WorkArray0, WorkArray0_sz);
DYNALLSTAT(int, WorkArray1, WorkArray1_sz);
DYNALLSTAT(int, WorkArray2, WorkArray2_sz);
DYNALLSTAT(int, WorkArray3, WorkArray3_sz);
DYNALLSTAT(int, WorkArray4, WorkArray4_sz);
DYNALLSTAT(int, WorkArray5, WorkArray5_sz);
DYNALLSTAT(int, WorkArray6, WorkArray6_sz);
DYNALLSTAT(int, WorkArray7, WorkArray7_sz);
DYNALLSTAT(int, Neighbs1, Neighbs1_sz);
DYNALLSTAT(int, Neighbs2, Neighbs2_sz);
DYNALLSTAT(int, TreeStack, TreeStack_sz);
DYNALLSTAT(TracesLevels*, Levels, Levels_sz);
DYNALLSTAT(trie*, TrieArray, TrieArray_sz);
DYNALLSTAT(grph_strct, TheGraph, TheGraph_sz);
DYNALLSTAT(set, active_nghs, active_nghs_sz);
#else
static TLS_ATTR int CStack[MAXN+1];
static TLS_ATTR int AUTPERM[MAXN];
static TLS_ATTR int BreakSteps[MAXN];
static TLS_ATTR int CurrOrbSize[MAXN];
static TLS_ATTR boolean Diff[MAXN];
static TLS_ATTR boolean Factorials[MAXN];
static TLS_ATTR int fix[MAXN];
static TLS_ATTR int IDENTITY_PERM[MAXN];
static TLS_ATTR int Markers[MAXN];
static TLS_ATTR int TreeMarkers[MAXN];
static TLS_ATTR int AutMarkers[MAXN];
static TLS_ATTR int MarkHitVtx[MAXN];
static TLS_ATTR int MultRefCells[MAXN];
static TLS_ATTR int NghCounts[MAXN];
static TLS_ATTR int OrbSize[MAXN];
static TLS_ATTR int OrbList[MAXN];
static TLS_ATTR pair PrmPairs[MAXN];
static TLS_ATTR int TempOrbList[MAXN];
static TLS_ATTR int RefCells[MAXN];
static TLS_ATTR searchtrie* RefPath[MAXN];
static TLS_ATTR RefCandInfo* RefCand[MAXN];
static TLS_ATTR int Singletons[MAXN];
static TLS_ATTR int SplCls[MAXN];
static TLS_ATTR int SplCnt[MAXN];
static TLS_ATTR int SplPos[MAXN];
static TLS_ATTR int StackMarkers[MAXN];
static TLS_ATTR int TheLongTrace[MAXN];
static TLS_ATTR int TEMPLAB[MAXN];
static TLS_ATTR int TEMPINVLAB[MAXN];
static TLS_ATTR int WeightsSeq[MAXN];
static TLS_ATTR int WorkArray[MAXN];
static TLS_ATTR int WorkArray0[MAXN];
static TLS_ATTR int WorkArray1[MAXN];
static TLS_ATTR int WorkArray2[MAXN];
static TLS_ATTR int WorkArray3[MAXN];
static TLS_ATTR int WorkArray4[MAXN];
static TLS_ATTR int WorkArray5[MAXN];
static TLS_ATTR int WorkArray6[MAXN];
static TLS_ATTR int WorkArray7[MAXN];
static TLS_ATTR int TreeStack[MAXN];
static TLS_ATTR TracesLevels Levels[MAXN];
static TLS_ATTR trie* TrieArray[MAXN];
static TLS_ATTR grph_strct TheGraph[MAXN];
static TLS_ATTR int Neighbs1[MAXN];
static TLS_ATTR int Neighbs2[MAXN];
static TLS_ATTR set active_nghs[MAXM];
#endif

#define PERMSTACK WorkArray1
#define CYCLES WorkArray1
#define HitCls WorkArray2
#define CYCOLR WorkArray2
#define HitVtx WorkArray3
#define CYLGTH WorkArray3
#define CYMULT WorkArray4
#define AutWeights WorkArray4
#define HitCount WorkArray5
#define ElmHitCll WorkArray5
#define CYCPOS WorkArray5
#define CellMarkers1 WorkArray6
#define CellMarkers2 WorkArray7
#define CYCHIT TempOrbList
#define LGHATTR RefCells
#define CYCREP MultRefCells
#define TempOrbSize TEMPLAB
#define AutomCount TEMPINVLAB
#define CanonIndices MarkHitVtx
#define NSFCells NghCounts
#define TreeNodes AutMarkers
#define SingNonSing Singletons

static TLS_ATTR FILE *outfile;

/* Brendan's SCHREIER */
static TLS_ATTR schreier  *gpB;              /* This will point to the Schreier structure */
static TLS_ATTR permnode  *gensB;            /* This will point to the stored generators  */
/* -------------------*/
static TLS_ATTR Candidate *GarbList;
static TLS_ATTR TracesLevels *RootLevel, *CurrLevel, *NextLevel, *FirstLevel, *ExpathLevel, *TCellLevel, *IndivLevel;
static TLS_ATTR trie *trieroot, *trieref;
static TLS_ATTR searchtrie *AutRoot;
static TLS_ATTR int *TempOrbits = NULL;
static TLS_ATTR sparsegraph read_graph;
static TLS_ATTR TracesVars tv;
static TLS_ATTR TracesInfo ti;
static TLS_ATTR TracesVerbCounters tvc;
static TLS_ATTR const boolean color = TRUE;
static TLS_ATTR boolean (*TARGETCELL)(sparsegraph*, Candidate*, Partition*, int, int, TracesLevels*);
static TLS_ATTR int num_codes;
static TLS_ATTR double start_time;
static trielist *STStart;

void
Traces(sparsegraph *g_arg, int *lab, int *ptn,
       int *orbits_arg, TracesOptions *options_arg, TracesStats *stats_arg,
       sparsegraph *canong_arg) {
    
    int i, j;
    int ord, next_cell, retval;
    trielist *STAux;
    Partition *CurrPart, *NextPart, *AuxPart;
    Candidate *CurrCand, *NextCand, *BestCand, *AuxCand;
    TracesLevels *AuxLevel, *ExitLevel;
    
    start_time = clock();
    outfile = (options_arg->outfile == NULL ? stdout : options_arg->outfile);
    
    const int n = g_arg->nv;
    const int m = SETWORDSNEEDED(n);
    
    num_codes = minint(g_arg->nde,32768)/2;
#if MAXN
    static TLS_ATTR Codes CodeArray[num_codes];
#endif
    
    
    if (g_arg->nv > (NAUTY_INFINITY-2))
    {
        fprintf(ERRFILE, "Traces: need n <= %d, but n=%d\n\n",
                NAUTY_INFINITY-2, g_arg->nv);
        return;
    }
    
    Allocate_Refine_Structures(n);
    Allocate_Preproc_Structures(n);
    
    trieroot = NULL;
    NextCand = GarbList = NULL;
    NextPart = NULL;
    FirstLevel = NULL;
    IndivLevel = NULL;
    
    Initialize_Traces_Variables(options_arg, stats_arg, orbits_arg, g_arg, canong_arg, n);
    
    /* if the graph is not a weighted one, free the weights array */
    if (!tv.options->weighted) {
        DYNFREE(g_arg->w,g_arg->wlen);
        g_arg->w = NULL;
    }
    
    /* Initialize statistics and timing structures */
    Initialize_Traces_Statistics(stats_arg,n);
    VERBOSITY(2) Initialize_Traces_Time_Variables();
    
    /* Initialize IDENTITY_PERM and lab and ptn in the unit partition case */
    if (tv.options->defaultptn) {
        for (i = 0; i < n; i++) {
            IDENTITY_PERM[i] = i;
            ptn[i] = NAUTY_INFINITY;
        }
        ptn[n-1] = 0;
        memcpy(lab, IDENTITY_PERM, n*sizeof(int));
    } else {
        for (i = 0; i < n; i++) {
            IDENTITY_PERM[i] = i;
        }
    }
    
    /* Initialize orbits and group */
    memcpy(orbits_arg, IDENTITY_PERM, n*sizeof(int));
    
    if (tv.options->generators) {
        tv.stats->numorbits = given_gens(g_arg, *tv.options->generators,
                                         orbits_arg, tv.options->digraph);
        newgroup(&gpB, NULL, n);
        gensB = *tv.options->generators;
        expandschreier(gpB, &gensB, n);
        ti.thegrouphaschanged = TRUE;
        ti.identitygroup = FALSE;
        memcpy(OrbList, gpB->orbits, n*sizeof(int));
    }
    else {
        newgroup(&gpB, &gensB, n);
        memcpy(OrbList, IDENTITY_PERM, n*sizeof(int));
        tv.stats->numorbits = n;
        ti.thegrouphaschanged = FALSE;
        ti.identitygroup = TRUE;
    }
    
    fprintf(outfile," cpu time after initializations = %.6f seconds\n",(clock()-start_time) / CLOCKS_PER_SEC);
    
    /* Initialize The Graph */
    copy_sg_structure(&read_graph, g_arg);
    
    tv.graph = &read_graph;
    tv.graph1 = g_arg;
    tv.cangraph = canong_arg;
    
    if (g_arg->w)
        memcpy(tv.graph->w, g_arg->w, tv.graph->wlen*sizeof(int));
    memcpy(tv.graph->e, g_arg->e, tv.graph->elen*sizeof(int));
    
    for (i=0; i<n; i++) {
        TheGraph[i].d = g_arg->d[i];
        if (TheGraph[i].d > tv.maxdeg) {
            tv.maxdeg = TheGraph[i].d;
        }
        if (TheGraph[i].d < tv.mindeg) {
            tv.mindeg = TheGraph[i].d;
        }
        TheGraph[i].e = tv.graph->e + g_arg->v[i];
        if (g_arg->w) {
            TheGraph[i].w = tv.graph->w + g_arg->v[i];
        }
        else
            TheGraph[i].w = NULL;
        TheGraph[i].one = FALSE;
    }
    
    fprintf(outfile," cpu time after graph initializations = %.6f seconds\n",(clock()-start_time) / CLOCKS_PER_SEC);
    
    ord = 0;
    /*----------- WEIGHTS --------------*/
    if (tv.options->weighted) {
        WeightCodes(n, g_arg->nde);
        fprintf(outfile, "TrieClass_tra\n");
        ord = trie_classify(n);
    }
    /*----------------------------------*/
    
    if ((tv.maxdeg == tv.mindeg) && (ord == 0)) ti.regular = TRUE; else ti.regular = FALSE;
    
    tv.currorbit = gpB->orbits;
    
    memcpy(AUTPERM, IDENTITY_PERM, n*sizeof(int));
    
    /* ran_init(1234);  any long int as an argument */
    
    /* The graph is sparse? */
    if (g_arg->nde < n || g_arg->nde / n < n / (g_arg->nde / n)) {
        ti.thegraphisparse = TRUE;
    }
    else {
        ti.thegraphisparse = FALSE;
    }
    
    retval = 0;
    
    RootLevel = CurrLevel = NewLevel(NULL,0,n);
    TCellLevel = NULL;
    
    /* Initialize candidate, partition, cells, orbits */
    CurrPart = CurrLevel->part = NewPartition(n);
    memset(CurrPart->inv, 0, n*sizeof(int));
    CurrCand = NewCandidate(n, &GarbList, TRUE);
    
    CurrCand->singcode = 0;
    TempOrbits = NULL;
    STStart = NULL;
    
    /* Degree/weight partition */
    if (ti.regular) {
        if (tv.options->defaultptn) {
            memcpy(CurrCand->lab, IDENTITY_PERM, n*sizeof(int));
            memcpy(CurrCand->invlab, IDENTITY_PERM, n*sizeof(int));
            CurrPart->cells = 1;
            CurrPart->cls[0] = n;
        }
        else {
            memcpy(CurrCand->lab, lab, n*sizeof(int));
            CurrPart->cells = 0;
            j = 0;
            for (i = 0; i < n; i++) {
                if (j) CurrPart->inv[i] = j;
                CurrCand->invlab[CurrCand->lab[i]] = i;
                if (!ptn[i]) {
                    CurrPart->cls[j] = i-j+1;
                    if (CurrPart->cls[j] == 1) {
                        CurrCand->singcode = MASHCOMM(CurrCand->singcode, CurrCand->lab[j]);
                    }
                    CurrPart->cells++;
                    j = i+1;
                }
            }
        }
    } else {
        if (tv.options->weighted) {
            CurrPart->cells = traces_classify_vertices(n, lab, ptn,
                                                       CurrCand, CurrPart, WeightsSeq);
        }
        else {
            CurrPart->cells = traces_classify_vertices (n, lab, ptn,
                                                        CurrCand, CurrPart, g_arg->d);
        }
    }
    fprintf(outfile," cpu time after vtx cless = %.6f seconds\n",(clock()-start_time) / CLOCKS_PER_SEC);
    
    memset(NghCounts,0,n*sizeof(int));
    
    /* Check for deg 1 vertices */
    ti.deg_one = Check_degree_one(g_arg, CurrCand, CurrPart, n);
    
    if (ti.deg_one) {
        tv.preprocessed = Preprocess(g_arg, &gensB, CurrCand, n, CurrPart);
//        PrintPartition(CurrCand->lab, CurrPart->cls, n, labelorg, TRUE, TRUE, TRUE);
    }
    
    if (tv.preprocessed) {
        memset(Diff,0,n*sizeof(boolean));
        for (i=0; i<n; i++) {
            if ((TheGraph[i].d > 1) && (tv.input_graph->d[i] != TheGraph[i].d)) {
                Diff[i] = TRUE;
            }
        }
    }
    
    fprintf(outfile," cpu time after preprocessing = %.6f seconds\n",(clock()-start_time) / CLOCKS_PER_SEC);
    
    Allocate_Traces_Structures(n);
    memset(fix, 0, n*sizeof(int));
    memset(Factorials, 0, n*sizeof(int));
    memset(CodeArray, 0, num_codes*sizeof(Codes));
    EMPTYSET(active_nghs,m);
    
    /* Initialization of Levels structure */
    Initialize_Level_Structure(CurrCand, CurrPart,n);
    
    /* Further initializations */
    VERBOSITY(2) Update_linelength();
    
    /* First refinement */
    if ((tv.preprocessed < 2) && (CurrPart->cells != n)) {
        Traces_refine(CurrCand,
                      CurrPart,
                      n,
                      n, /* int targetcell (n=notargetcell) */
                      0, /* int num_indv */
                      CurrPart->code, /* int startcode */
                      0,  /* int make_code */
                      FALSE, /* boolean trc */
                      FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                      FALSE  /* boolean sng */
                      );
    }
    fprintf(outfile," cpu time after first refinement = %.6f seconds\n",(clock()-start_time) / CLOCKS_PER_SEC);
    
    /* SINGLETONS */
    RootLevel->singstart = RootLevel->singend = 0;
    for (i=0; i<n; i+=RootLevel->part->cls[i]) {
        if (RootLevel->part->cls[i] == 1) {
            Singletons[(RootLevel->singend)++] = i;
        }
    }
    
    CurrCand->name = CurrCand->keptname = 0;
    CurrCand->singcode = 1;
    VERBOSITY(1) Print_Level(*(RootLevel), 0, n);
    
    if (CurrPart->cells == n) {
        tv.stats->canupdates++;
        /* CANONICAL FORM ? */
        BestCand = CurrCand;
    }
    else {
        CurrLevel->next = NextLevel = FirstLevel = NewLevel(CurrLevel,1,n);
        FirstLevel->singstart = FirstLevel->singend = CurrLevel->singend;
        NextLevel->part = NewPartition(n);
        
        STStart = searchtrie_new(n);
        CurrCand->stnode = tv.strielist->triearray;
        NextCand = NewCandidate(n, &GarbList, TRUE);
        NextPart = NewPartition(n);
        
        CurrLevel->listcounter = 1;
        NextLevel->updates = 0;
        NextLevel->tgtfrom = CurrLevel;
        NextLevel->longtrace_end = 0;
        NextLevel->longtrace_expath_end = 0;
        
        memset(Work_Array, 0, n*sizeof(int));
        
        /* Main loop */
        do {
            if (tv.compstage != 1) {
                CurrCand = CurrLevel->liststart;
                CurrPart = CurrLevel->part;
            }
            
            if (CurrCand) {
                switch (tv.compstage) {
                    case 0:
                        retval = CompStage(g_arg, CurrPart, NextPart, CurrCand, NextCand, m, n);
                        break;
                    case 1:
                        if (!TempOrbits) {
                            memcpy(WorkArray1, tv.currorbit, n*sizeof(int));
                            TempOrbits = WorkArray1;
                        }
                        retval = CompStage1(g_arg, CurrPart, NextPart, CurrCand, NextCand, m, n);
                        break;
                    case 2:
                        retval = CompStage2(g_arg, CurrPart, NextPart, CurrCand, NextCand, m, n);
                        break;
                    default:
                        break;
                }
                
                if (retval == NAUTY_ABORTED)
                    tv.stats->errstatus = NAUABORTED;
                else if (retval == NAUTY_KILLED) {
                    tv.stats->errstatus = NAUKILLED;
                    FREE_ALL;
                    return;
                }
            }
            
            /* NEXT CANDIDATE */
            switch (tv.compstage) {
                case 0:
                    VERBOSITY(2) Update_linelength();   //  check this!!
                    /* NEXT LEVEL */
                    if (CurrLevel->liststart == NULL) {
                        if (!NextLevel->next) {
                            CurrLevel = NextLevel;
                            NextLevel = ExitLevel = NULL;
                            break;
                        }
                        NextLevel->next->part = CurrLevel->part;
                        CurrLevel->part = NULL;
                        CurrLevel = NextLevel;
                        NextLevel = NextLevel->next;
                        if (NextLevel) {
                            NextLevel->singstart = NextLevel->singend = CurrLevel->singend;
                            AuxPart = CurrLevel->part;
                            AuxCand = CurrLevel->liststart;
                            next_cell = NextLevel->tgtcell;
                            memset(CodeArray, 0, num_codes*sizeof(Codes));
                        }
                    }
                    ExitLevel = NextLevel;
                    break;
                case 1:
                    ExitLevel = NextLevel;
                    break;
                case 2:
                    if (!CurrCand) {
                        ExitLevel = NULL;
                        CurrLevel = NextLevel;
                    }
                    break;
                default:
                    break;
            }
        }
        while (ExitLevel);
        /* End Main loop */
        
        if (!retval) {
            if (CurrLevel->level) {
                tv.stats->treedepth = CurrLevel->level;
                VERBOSITY(1) Print_Level(*(CurrLevel), CurrLevel->level, n);
            }
            
            AuxCand = CurrLevel->liststart;
            while (!AuxCand->do_it) {
                AuxCand = AuxCand->next;
            }
            
            /* CANONICAL FORM ? */
            if (tv.options->getcanon) {
                BestCand = AuxCand;
                if (CurrLevel->part->cells == tv.finalnumcells) {
                    if (CurrLevel->part->cells < n) {
                        Discretize(BestCand, CurrLevel->part, n);
                    }
                }
                
                AuxCand = AuxCand->next;
                while (AuxCand) {
                    if (AuxCand->do_it) {
                        if (CurrLevel->part->cells == tv.finalnumcells) {
                            if (CurrLevel->part->cells < n) {
                                Discretize(AuxCand, CurrLevel->part, n);
                            }
                        }
                        
                        if (comparelab_traces(g_arg, BestCand->lab, BestCand->invlab,
                                              AuxCand->lab, AuxCand->invlab,
                                              CurrLevel->part->cls) == 1) {
                            BestCand = AuxCand;
                            tv.stats->canupdates++;
                            if (tv.options->usercanonproc != NULL)
                            {
                                (*tv.options->usercanonproc)((graph*)g_arg, lab, (graph*)canong_arg, tv.stats->canupdates, CurrCand->code, m, n);
                            }
                        }
                    }
                    AuxCand = AuxCand->next;
                }
                
                grouporderplus(g_arg, BestCand, CurrLevel->part, &gensB,
                               &(tv.stats->grpsize1), &(tv.stats->grpsize2), n);
                
                VERBOSITY(1) {
                    if (FirstLevel->tgtpos < n) {
                        AuxLevel = FirstLevel;
                        Print_Line(32,"-",TRUE);
                        fprintf(outfile, "Canonical: ");
                        while (AuxLevel) {
                            fprintf(outfile, tv.digstring, BestCand->lab[AuxLevel->tgtpos]+labelorg);
                            AuxLevel = AuxLevel->next;
                        }
                        fprintf(outfile, "\n");
                    }
                }
            }
            else {
                CurrLevel->part->cells = tv.finalnumcells;
                grouporderplus(g_arg, AuxCand, CurrLevel->part, &gensB, &(tv.stats->grpsize1), &(tv.stats->grpsize2), n);
            }
            
            VERBOSITY(1) {
                if (tv.linelgth < 40) {
                    tv.linelgth = 40;
                }
                Print_Line(32,"-",TRUE);
            }
            
        }
    }
    
    VERBOSITY(2) {
        fprintf(outfile, "group time: %.6f, %.6f, %.6f; total: %.6f; exp_paths time: %.6f; aut_check time: %.6f\n%lu refinement%s interrupted by trace comparison; special cells: %d\n------\n",
                tvc.schreier1/CLOCKS_PER_SEC,
                tvc.schreier2/CLOCKS_PER_SEC,
                tvc.schreier3/CLOCKS_PER_SEC,
                (tvc.schreier1+tvc.schreier2+tvc.schreier3)/CLOCKS_PER_SEC,
                tvc.expaths/CLOCKS_PER_SEC,
                tvc.autchk/CLOCKS_PER_SEC,
                SS(tv.stats->interrupted, "", "s"),
                tvc.specialgens);
    }
    VERBOSITY(3) {
        fprintf(outfile, "CPYCAND(0): %d, ID<-TMPORB(1): %d, LAB(2): %d, PART(3): %d, TEMP(4)->: %d, TEMP(5)<-: %d, CHKFORAUT(6): %d, ISAUT(7): %d, ContaTC: %d\n", tvc.conta0, tvc.conta1, tvc.conta2, tvc.conta3, tvc.conta4, tvc.conta5, tvc.conta6, tvc.conta7, tvc.contatc);
    }
    
    if (tv.options->getcanon && canong_arg) {
        canong_arg->nv  = g_arg->nv;
        canong_arg->nde  = g_arg->nde;
        memcpy(lab, BestCand->lab, n*sizeof(int));
        if (canong_arg) memcpy(CurrPart->inv, BestCand->invlab, n*sizeof(int));
        if (tv.options->weighted) SWG_ALLOC(*canong_arg, g_arg->nv, g_arg->nde, "traces canong");
        else SG_ALLOC(*canong_arg, g_arg->nv, g_arg->nde, "traces canong");
        
        updatecan_traces(g_arg, canong_arg, lab, BestCand->invlab, 0, tv.options->weighted);  // ???? INVLAB ???
        if (tv.options->usercanonproc != NULL) {
            (*tv.options->usercanonproc)((graph*)g_arg, lab, (graph*)canong_arg, tv.stats->canupdates, CurrCand->code, m, n);
        }
    }
    
    traces_freedyn();
    FREE_ALL;
    
    return;
}

boolean Trace_Check(int *Tr, int *Ind, int Arg, int *End, int Which, boolean *newtrace) {
    int *TracePos;
    
    TracePos = Tr+(*Ind);
    H_VERBOSITY {
        switch (Which) {
            case 0:
                fprintf(outfile,"\033[1;34m");
                break;
            case 1:
                fprintf(outfile,"\033[1;32m");
                break;
            case 2:
                fprintf(outfile,"\033[1;33m");
                break;
            case 3:
                fprintf(outfile,"\033[1;35m");
                break;
            default:
                break;
        }
        fprintf(outfile," %d\033[0m",Arg);
    }
    if (*newtrace) {
        *TracePos = Arg;
        H_VERBOSITY fprintf(outfile,"*");
    }
    else {
        if (*Ind < *End) {
            if (*TracePos != Arg) {
                if (*TracePos > Arg) {
                    H_VERBOSITY fprintf(outfile," ## %d %d\n", *TracePos, Arg);
                    return FALSE;
                }
                else {
                    *TracePos = Arg;
                    *newtrace = TRUE;
                    H_VERBOSITY fprintf(outfile," NT1");
                }
            }
        }
        else {
            *TracePos = Arg;
            *newtrace = TRUE;
            H_VERBOSITY fprintf(outfile," +");
        }
    }
    (*Ind)++;
    
    return TRUE;
}

/******************************************************************************
 *                                                                            *
 *  traces_classify_vertices(n, *lab, *ptn, *Cand, *Part, *RefArray)          *
 *  partitions each cell of Cand->ptn according to the values of RefArray     *
 *                                                                            *
 *****************************************************************************/

int
traces_classify_vertices (int n, int *lab, int *ptn, Candidate *Cand, Partition *Part, int *RefArray) {
    
    int i, j, k, aux, cells, end;
    VERB_PRINT("TCV",3,FALSE)
    
    memcpy(Cand->lab, lab, n*sizeof(int));
    
    cells = 0;
    j = 0;
    
    for (i = 0; i < n; i++) {
        WorkArray1[i] = RefArray[Cand->lab[i]];
        if (!ptn[i]) {
            cells++;
            sort2ints(WorkArray1+j,Cand->lab+j,i-j+1);
            
            aux = WorkArray1[j];
            Part->cls[j] = 1;
            Part->inv[j] = j;
            Cand->invlab[Cand->lab[j]] = j;
            
            if (i == j) {
                Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[j]);
                j++;
            } else {
                end = i+1;
                for (k=j+1; k<end; k++) {
                    if (WorkArray1[k] == aux) {
                        (Part->cls[j])++;
                        Part->inv[k] = j;
                        Cand->invlab[Cand->lab[k]] = k;
                    } else {
                        if (Part->cls[j] == 1) {
                            Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[j]);
                        }
                        cells++;
                        j = k;
                        aux = WorkArray1[j];
                        Part->cls[j] = 1;
                        Part->inv[j] = j;
                        Cand->invlab[Cand->lab[j]] = j;
                    }
                }
                j = end;
            }
        }
    }
    return cells;
}

int Traces_refine(Candidate *Cand,  /* Candidate */
                  Partition *Part,  /* Partition */
                  int n,            /* vertices */
                  int tcell,        /* target cell */
                  int num_indv,     /* 0,1,2 */
                  int startcode,    /* starting code */
                  int make_code,    /* code flag */
                  boolean trc,      /* trace flag */
                  int mrf,          /* multirefinement flag */
                  boolean sng) {    /* singletons flag */
    
    int i, j, k, c, c_end, loop_end, i1;
    int labi, value, currcell_deg;
    int HitClsInd, SplInd, SplCntInd, SingInd;
    int CStackInd, CStackInd_Size1, CStackEnd, CStackEnd_Size1;
    int LongTrace_ind, LongTrace_end;
    int hitcell, newcell, splitcell, splitcell_end, currentcell, currentcell_end;
    unsigned int longcode, longcode_size1;
    int vtxcode, quotcode, cellcode;
    boolean newtrace, Sparse = TRUE, right_cell, some_split;
    int *lab, *cls, *InvLab, *SplCell, *LabCell, *nghb;
    int BigCell, BigCellPos, BigCellSize;
    int currentweight, weightstart, weightend;
    int next_target, next_target_sz, indiv_vtx, cell_of_indivtx, aux_target;
    int cc_count;
    const int first = 0;
    int no_split_c;
    int max_no_split;
    
#define THESTACKISEMPTY ((CStackEnd_Size1 == CStackInd_Size1) && (CStackEnd == CStackInd))
    
    VERBOSITY(4) {
        fprintf(outfile, "[%d-%d-%d-%d (cells %d)]\n",trc,mrf,sng,make_code,Part->cells);
    }
    
    /* Stack Initialization */
    CStackInd = CStackEnd = n;
    CStackInd_Size1 = CStackEnd_Size1 = 0;
    SETMARK(StackMarkers,tv.stackmark)
    if (tv.compstage > 0) {
        tv.indiv_count = 0;
    }
    
    newtrace = FALSE;
    if (trc) {
        LongTrace_end = NextLevel->longtrace_end;
        LongTrace_ind = 0;
        if (LongTrace_end == LongTrace_ind) {
            newtrace = TRUE;
        }
    }
    if (sng) {
        SingInd = NextLevel->singstart + num_indv;
    }
    
    tv.augmented_cells = Part->cells;
    
    lab = Cand->lab;
    InvLab = Cand->invlab;
    cls = Part->cls;
    
    if (!num_indv) { /* 1 or 2 if the partition comes from individualization, 0 otherwise */
        for (i=0; i<n; i+=cls[i]) {
            if (cls[i] == 1) {
                CStack[CStackEnd_Size1++] = i;
            } else {
                CStack[CStackEnd--] = i;
            }
            StackMarkers[i] = tv.stackmark;
        }
    } else {
        CStack[0] = tcell+cls[tcell];
        CStackEnd_Size1 = 1;
        StackMarkers[tcell+cls[tcell]] = tv.stackmark;
    }
    
    max_no_split = 6;
    if (mrf) {
        indiv_vtx = first;
        ExpathLevel = IndivLevel = NextLevel;
        do {
            if (ExpathLevel->next) {
                ExpathLevel = ExpathLevel->next;
                next_target = ExpathLevel->tgtcell;
                next_target_sz = ExpathLevel->tgtsize;
            } else break;
        } while (cls[ExpathLevel->tgtpos] == 1);
        if (ExpathLevel->level >= NextLevel->first_expath_lgh-1) {
            max_no_split = NAUTY_INFINITY;
        }
    }
    
    if (make_code) {
        longcode = longcode_size1 = startcode;
    }
    cc_count = 0;
    no_split_c = 0;
    
    /* CStack loop */
    while ((CStackEnd_Size1 > CStackInd_Size1) || (CStackEnd < CStackInd)) {
        H_VERBOSITY {
            DYNALLSTAT(int, CLASS_ARR, CLASS_ARR_sz);
            DYNALLSTAT(int, NEIGH_VTX, NEIGH_VTX_sz);
            
            DYNALLOC1(int, CLASS_ARR, CLASS_ARR_sz, n, "CLASS_ARR");
            DYNALLOC1(int, NEIGH_VTX, NEIGH_VTX_sz, n, "NEIGH_VTX");
            
            quotcode = 1;
            PrintPartition(lab, cls, n, labelorg, TRUE, TRUE, TRUE);
            for (i=0; i<n; i+=cls[i]) {
                cellcode = 1;
                for (j=i; j<i+cls[i]; j++) {
                    fprintf(outfile, " %3d (%3d):", j,lab[j]);
                    if (j==i+cls[i]-1) {
                        fprintf(outfile, "- ", j,lab[j]);
                    } else {
                        fprintf(outfile, "| ", j,lab[j]);
                    }
                    vtxcode = 1;
                    nghb =  TheGraph[lab[j]].e;
                    i1 = 0;
                    for (k=0; k<TheGraph[lab[j]].d; k++) {
                        CLASS_ARR[i1] = Part->inv[InvLab[nghb[k]]];
                        NEIGH_VTX[i1++] = nghb[k];
                        vtxcode = MASHCOMM(vtxcode, Part->inv[InvLab[nghb[k]]]);
                    }
                    sort2ints(CLASS_ARR,NEIGH_VTX,i1);
                    Print2Vect(CLASS_ARR,NEIGH_VTX,0,i1,labelorg,FALSE);
                    cellcode = MASHCOMM(cellcode,vtxcode);
                    fprintf(outfile," v%d c%d",vtxcode,cellcode);
                    if (j != i+cls[i]-1) {
                        fprintf(outfile,"\n");
                    }
                }
                quotcode = MASHNONCOMM(quotcode,cellcode);
                fprintf(outfile," q%d\n",quotcode);
            }
        }
        
        weightend = 0;
        some_split = FALSE;
        SET2MARKS(Markers, MarkHitVtx, tv.mark)
        
        if (Part->cells == n) {
            if (trc) {
                if (!Trace_Check(TheLongTrace, &LongTrace_ind, CLEANUP_CODES(longcode), &LongTrace_end, 3, &newtrace)) {
                    VERBOSITY(4) fprintf(outfile,"Ret0(A)\n");
                    return 0;
                }
            }
            if (make_code) {
                longcode_size1 = MASHNONCOMM(longcode_size1, longcode);
                longcode = Part->cells;
            }
            break;
        }
        
        /* Pop the current cell out of the stack, size greater than 1 first
         if (CStackEnd < CStackInd) {
         currentcell = CStack[CStackInd--];
         } else {
         currentcell = CStack[CStackInd_Size1++];
         }
         */
        
        /* Pop the current cell out of the stack, size 1 first */
        if (CStackEnd_Size1 > CStackInd_Size1) {
            currentcell = CStack[CStackInd_Size1++];
        } else {
            Select_from_CStack(cls, CStackInd, CStackEnd);
            currentcell = CStack[CStackInd--];
        }
        currentcell_end = currentcell+cls[currentcell];
        StackMarkers[currentcell] = 0;
        labi = lab[currentcell];
        currcell_deg = TheGraph[labi].d;
        nghb =  TheGraph[labi].e;
        
//        fprintf(outfile,"cc: %d, size: %d; first: %d; cells: %d; TheGraph[lab[currentcell]].d: %d\n",currentcell, cls[currentcell],labi,Part->cells,TheGraph[labi].d);
        do {
            weightstart = weightend;
            if (tv.options->weighted) {
                currentweight = (TheGraph[labi].w)[weightstart];
                while ((currcell_deg > weightend) && ((TheGraph[labi].w)[weightend] == currentweight)) {
                    weightend++;
                }
            } else {
                weightend = TheGraph[labi].d;
            }
            if (weightend < 0) {
                break;
            }
            
            /* Analysis of occurrences of neighbors of the current cell */
            /* The list of cells with neighbors in the current cell is  built */
            if (cls[currentcell] == 1) {            /* SINGLETON CURRENT CELL CASE */
                longcode_size1 = MASHCOMM(longcode_size1, currentcell);
                H_VERBOSITY {
                    fprintf(outfile,"%5d %5d) SI",++cc_count,Part->cells);
                    fprintf(outfile,"\033[1;31m %d (%d)\033[0m",currentcell,lab[currentcell]+labelorg);
                    fprintf(outfile,"\033[1;35m [%d %d]\033[0m",CStackEnd_Size1,CStackEnd);
                    fprintf(outfile," CurrentCell: %d ",currentcell);
                }
                
//                if (TheGraph[lab[currentcell]].d == 1) {
                if (FALSE) {
                    k = nghb[0];
                    value = Part->inv[InvLab[k]];
                    if (cls[value] > 1) {
                        if (InvLab[k] != value) {
                            lab[InvLab[k]] = lab[value];
                            InvLab[lab[value]] = InvLab[k];
                            lab[value] = k;
                            InvLab[k] = value;
                        }
                        longcode = MASHCOMM(longcode, value);
                        // aggiungere Trace_Check
                        cls[value+1] = cls[value] - 1;
                        cls[value] = 1;
                        for (j=0; j<cls[value+1]; j++) {
                            Part->inv[j+value+1]=value+1;
                        }
                        CStack[CStackEnd_Size1++] = value;
                        if (cls[value+1] == 1) {
                            CStack[CStackEnd_Size1++] = value+1;
                        } else {
                            CStack[CStackEnd--] = value+1;
                        }
                        Part->cells++;
                                                
                        if (tv.compstage == 1) trieref = trie_make(trieref, CLEANUP_CODES(longcode), n);
                        if (tv.compstage == 2) {
                            trieref = trie_comp(trieref, CLEANUP_CODES(longcode));
                            if (!trieref) {
                                VERBOSITY(2) fprintf(outfile,"interr.(x%d)", Part->cells);
                                return 0;
                            }
                        }
                        
                    }
                }
                else
                {

                    /* NEIGHCOUNT_SING_MULT */
                    HitClsInd = 0;
                    for (j = weightstart; j < weightend; ++j) {
                        k = nghb[j];
                        value = Part->inv[InvLab[k]];
                        if (cls[value] > 1) {
                            if (Markers[value] != tv.mark) {
                                Markers[value] = tv.mark;
                                ElmHitCll[value] = value;
                                HitCls[HitClsInd++] = value;
                            }
                            HitVtx[ElmHitCll[value]++] = k;
                        } else {
                            longcode = MASHCOMM(longcode, value);
                        }
                    }
                    /* END NEIGHCOUNT_SING_MULT */
                    
                    tv.mark++;
                    
                    /* FIND_SPLIT_CELLS */
                    SplInd = 0;
                    for (j = 0; j < HitClsInd; j++) {
                        hitcell = HitCls[j];
                        ElmHitCll[hitcell] -= hitcell;
                        if ((ElmHitCll[hitcell] > 0) && (ElmHitCll[hitcell] < cls[hitcell])) {
                            SplCls[SplInd++] = hitcell;
                        } else {
                            longcode = MASHCOMM(longcode, hitcell);
                        }
                    }
                    
                    H_VERBOSITY fprintf(outfile," [%d split%s]",SS(SplInd, "", "s"));
                    
                    /* SPLITTING: SINGLETON CC CASE */
                    if (SplInd) {
                        some_split = TRUE;
                        if (trc) {
                            if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplInd, &LongTrace_end, 1, &newtrace)) {
                                VERBOSITY(4) fprintf(outfile,"Ret0(B)\n");
                                return 0;
                            }
                        }
                        
                        /* Sorting the cells to be split */
                        sortints(SplCls, SplInd);
                        
                        /* REARRANGE_CELLS */
                        for (j = 0; j < SplInd; j++) {
                            splitcell = SplCls[j];
                            H_VERBOSITY fprintf(outfile,"\n        \033[1;36m SC%d(%d)\033[0m", splitcell, cls[splitcell]);
                            //                        PrintPartition(lab, cls, n, labelorg, TRUE, TRUE, TRUE);
                            if (StackMarkers[splitcell] == tv.stackmark) {
                                H_VERBOSITY fprintf(outfile,"\033[1;36m*\033[0m");
                            }
                            
                            cls[splitcell] = cls[splitcell]-ElmHitCll[splitcell];
                            newcell = splitcell+cls[splitcell];
                            if (tv.compstage == 1) trieref = trie_make(trieref, newcell, n);
                            if (tv.compstage == 2) {
                                trieref = trie_comp(trieref, newcell);
                                if (!trieref) {
                                    VERBOSITY(2) fprintf(outfile,"interr.(a%d)", Part->cells);
                                    return 0;
                                }
                            }
                            cls[newcell] = ElmHitCll[splitcell];
                            if (trc) {
                                if (!Trace_Check(TheLongTrace, &LongTrace_ind, newcell, &LongTrace_end, 0, &newtrace)) {
                                    VERBOSITY(4) fprintf(outfile,"Ret0(C)\n");
                                    return 0;
                                }
                            }
                            H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",newcell,cls[newcell]);
                            
                            Part->cells++;
                            
                            if (StackMarkers[splitcell] != tv.stackmark) {
                                if (cls[newcell] <= cls[splitcell]) {
                                    if (cls[newcell] == 1) {
                                        CStack[CStackEnd_Size1++] = newcell;
                                    } else {
                                        CStack[CStackEnd--] = newcell;
                                    }
                                    H_VERBOSITY fprintf(outfile," [%d]",newcell);
                                    StackMarkers[newcell] = tv.stackmark;
                                }
                                else {
                                    if (cls[splitcell] == 1) {
                                        CStack[CStackEnd_Size1++] = splitcell;
                                    } else {
                                        CStack[CStackEnd--] = splitcell;
                                    }
                                    H_VERBOSITY fprintf(outfile," [%d]",splitcell);
                                    StackMarkers[splitcell] = tv.stackmark;
                                }
                            }
                            else {
                                if (cls[newcell] == 1) {
                                    CStack[CStackEnd_Size1++] = newcell;
                                } else {
                                    CStack[CStackEnd--] = newcell;
                                }
                                H_VERBOSITY fprintf(outfile," [%d]",newcell);
                                StackMarkers[newcell] = tv.stackmark;
                            }
                            
                            /* Update lab, invlab, Part->inv */
                            SplCell = HitVtx+splitcell;
                            loop_end = cls[newcell];
                            LabCell = lab+newcell;
                            for (k = 0; k < loop_end; k++) {
                                c = SplCell[k];
                                i = LabCell[k];
                                Part->inv[newcell+k] = newcell;
                                lab[InvLab[c]] = i;
                                InvLab[i] = InvLab[c];
                                LabCell[k] = c;
                                InvLab[c] = newcell+k;
                            }
                            if (sng) {
                                if (cls[splitcell] == 1) {
                                    Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[splitcell]);
                                    if (newtrace) Singletons[SingInd] = splitcell;
                                    SingInd++;
                                }
                                if (cls[newcell] == 1) {
                                    Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[newcell]);
                                    if (newtrace) Singletons[SingInd] = newcell;
                                    SingInd++;
                                }
                            }
                        }
                        /* END REARRANGE_CELLS */
                    }
                    if (tv.compstage == 1) trieref = trie_make(trieref, CLEANUP_CODES(longcode), n);
                    if (tv.compstage == 2) {
                        trieref = trie_comp(trieref, CLEANUP_CODES(longcode));
                        if (!trieref) {
                            VERBOSITY(2) fprintf(outfile,"interr.(x%d)", Part->cells);
                            return 0;
                        }
                    }
                    
                    if (trc) {
                        if (!Trace_Check(TheLongTrace, &LongTrace_ind, CLEANUP_CODES(longcode), &LongTrace_end, 3, &newtrace)) {
                            VERBOSITY(4) fprintf(outfile,"Ret0(D)\n");
                            return 0;
                        }
                    }
                    if (make_code) {
                        longcode_size1 = MASHNONCOMM(longcode_size1, longcode);
                        longcode = Part->cells;
                    }
                    H_VERBOSITY fprintf(outfile,"\n");
                    
                }
                
                //                /* NEIGHCOUNT_SING_MULT */
                //                HitClsInd = 0;
                //                for (j = weightstart; j < weightend; ++j) {
                //                    k = nghb[j];
                //                    value = Part->inv[InvLab[k]];
                //                    if (cls[value] > 1) {
                //                        if (Markers[value] != tv.mark) {
                //                            Markers[value] = tv.mark;
                //                            ElmHitCll[value] = value;
                //                            HitCls[HitClsInd++] = value;
                //                        }
                //                        HitVtx[ElmHitCll[value]++] = k;
                //                    } else {
                //                        longcode = MASHCOMM(longcode, value);
                //                    }
                //                }
                //                /* END NEIGHCOUNT_SING_MULT */
                //
                //                tv.mark++;
                //
                //                /* FIND_SPLIT_CELLS */
                //                SplInd = 0;
                //                for (j = 0; j < HitClsInd; j++) {
                //                    hitcell = HitCls[j];
                //                    ElmHitCll[hitcell] -= hitcell;
                //                    if ((ElmHitCll[hitcell] > 0) && (ElmHitCll[hitcell] < cls[hitcell])) {
                //                        SplCls[SplInd++] = hitcell;
                //                    } else {
                //                        longcode = MASHCOMM(longcode, hitcell);
                //                    }
                //                }
                //
                //                H_VERBOSITY fprintf(outfile," [%d split%s]",SS(SplInd, "", "s"));
                //
                //                /* SPLITTING: SINGLETON CC CASE */
                //                if (SplInd) {
                //                    some_split = TRUE;
                //                    if (trc) {
                //                        if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplInd, &LongTrace_end, 1, &newtrace)) {
                //                            VERBOSITY(4) fprintf(outfile,"Ret0(B)\n");
                //                            return 0;
                //                        }
                //                    }
                //
                //                    /* Sorting the cells to be split */
                //                    sortints(SplCls, SplInd);
                //
                //                    /* REARRANGE_CELLS */
                //                    for (j = 0; j < SplInd; j++) {
                //                        splitcell = SplCls[j];
                //                        H_VERBOSITY fprintf(outfile,"\n        \033[1;36m SC%d(%d)\033[0m", splitcell, cls[splitcell]);
                //                        //                        PrintPartition(lab, cls, n, labelorg, TRUE, TRUE, TRUE);
                //                        if (StackMarkers[splitcell] == tv.stackmark) {
                //                            H_VERBOSITY fprintf(outfile,"\033[1;36m*\033[0m");
                //                        }
                //
                //                        cls[splitcell] = cls[splitcell]-ElmHitCll[splitcell];
                //                        newcell = splitcell+cls[splitcell];
                //                        if (tv.compstage == 1) trieref = trie_make(trieref, newcell, n);
                //                        if (tv.compstage == 2) {
                //                            trieref = trie_comp(trieref, newcell);
                //                            if (!trieref) {
                //                                VERBOSITY(2) fprintf(outfile,"interr.(a%d)", Part->cells);
                //                                return 0;
                //                            }
                //                        }
                //                        cls[newcell] = ElmHitCll[splitcell];
                //                        if (trc) {
                //                            if (!Trace_Check(TheLongTrace, &LongTrace_ind, newcell, &LongTrace_end, 0, &newtrace)) {
                //                                VERBOSITY(4) fprintf(outfile,"Ret0(C)\n");
                //                                return 0;
                //                            }
                //                        }
                //                        H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",newcell,cls[newcell]);
                //
                //                        Part->cells++;
                //
                //                        if (StackMarkers[splitcell] != tv.stackmark) {
                //                            if (cls[newcell] <= cls[splitcell]) {
                //                                if (cls[newcell] == 1) {
                //                                    CStack[CStackEnd_Size1++] = newcell;
                //                                } else {
                //                                    CStack[CStackEnd--] = newcell;
                //                                }
                //                                H_VERBOSITY fprintf(outfile," [%d]",newcell);
                //                                StackMarkers[newcell] = tv.stackmark;
                //                            }
                //                            else {
                //                                if (cls[splitcell] == 1) {
                //                                    CStack[CStackEnd_Size1++] = splitcell;
                //                                } else {
                //                                    CStack[CStackEnd--] = splitcell;
                //                                }
                //                                H_VERBOSITY fprintf(outfile," [%d]",splitcell);
                //                                StackMarkers[splitcell] = tv.stackmark;
                //                            }
                //                        }
                //                        else {
                //                            if (cls[newcell] == 1) {
                //                                CStack[CStackEnd_Size1++] = newcell;
                //                            } else {
                //                                CStack[CStackEnd--] = newcell;
                //                            }
                //                            H_VERBOSITY fprintf(outfile," [%d]",newcell);
                //                            StackMarkers[newcell] = tv.stackmark;
                //                        }
                //
                //                        /* Update lab, invlab, Part->inv */
                //                        SplCell = HitVtx+splitcell;
                //                        loop_end = cls[newcell];
                //                        LabCell = lab+newcell;
                //                        for (k = 0; k < loop_end; k++) {
                //                            c = SplCell[k];
                //                            i = LabCell[k];
                //                            Part->inv[newcell+k] = newcell;
                //                            lab[InvLab[c]] = i;
                //                            InvLab[i] = InvLab[c];
                //                            LabCell[k] = c;
                //                            InvLab[c] = newcell+k;
                //                        }
                //                        if (sng) {
                //                            if (cls[splitcell] == 1) {
                //                                Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[splitcell]);
                //                                if (newtrace) Singletons[SingInd] = splitcell;
                //                                SingInd++;
                //                            }
                //                            if (cls[newcell] == 1) {
                //                                Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[newcell]);
                //                                if (newtrace) Singletons[SingInd] = newcell;
                //                                SingInd++;
                //                            }
                //                        }
                //                    }
                //                    /* END REARRANGE_CELLS */
                //                }
                //                if (tv.compstage == 1) trieref = trie_make(trieref, CLEANUP_CODES(longcode), n);
                //                if (tv.compstage == 2) {
                //                    trieref = trie_comp(trieref, CLEANUP_CODES(longcode));
                //                    if (!trieref) {
                //                        VERBOSITY(2) fprintf(outfile,"interr.(x%d)", Part->cells);
                //                        return 0;
                //                    }
                //                }
                //
                //                if (trc) {
                //                    if (!Trace_Check(TheLongTrace, &LongTrace_ind, CLEANUP_CODES(longcode), &LongTrace_end, 3, &newtrace)) {
                //                        VERBOSITY(4) fprintf(outfile,"Ret0(D)\n");
                //                        return 0;
                //                    }
                //                }
                //                if (make_code) {
                //                    longcode_size1 = MASHNONCOMM(longcode_size1, longcode);
                //                    longcode = Part->cells;
                //                }
                //                H_VERBOSITY fprintf(outfile,"\n");
            }
            else {
                if (ti.thegraphisparse) {
                    
                    H_VERBOSITY {
                        fprintf(outfile,"%5d %5d) SP", ++cc_count, Part->cells);
                        fprintf(outfile,"\033[1;31m %d\033[0m",currentcell);
                        fprintf(outfile," (%d)",cls[currentcell]);
                        fprintf(outfile,"\033[1;35m [%d %d]\033[0m",CStackEnd_Size1,CStackEnd);
                    }
                    
                    /* NEIGHCOUNT_SPARSE_MULT */
                    HitClsInd = 0;
                    if (cls[currentcell] != n) {
                        for (i = currentcell; i < currentcell_end; i++) {
                            labi = lab[i];
                            nghb = TheGraph[labi].e;
                            for (j = weightstart; j < weightend; j++) {
                                k = nghb[j];
                                if (MarkHitVtx[k] == tv.mark) {
                                    NghCounts[k]++;
                                }
                                else {
                                    value = Part->inv[InvLab[k]];
                                    if (cls[value] > 1) {
                                        MarkHitVtx[k] = tv.mark;
                                        NghCounts[k] = 1;
                                        if (Markers[value] != tv.mark) {
                                            HitCls[HitClsInd++] = value;
                                            Markers[value] = tv.mark;
                                            HitVtx[value] = k;
                                            ElmHitCll[value] = 1;
                                        }
                                        else {
                                            HitVtx[value+ElmHitCll[value]++] = k;
                                        }
                                    } else {
                                        longcode = MASHCOMM(longcode, value);
                                    }
                                }
                            }
                        }
                    }
                    //                    PrintVect(HitVtx,0,n,labelorg,TRUE);
                    /* End NEIGHCOUNT_SPARSE_MULT */
                    
                    tv.mark++;
                    
                    SplInd = 0;
                    SplCls[0] = n;
                    for (j = 0; j < HitClsInd; j++) {
                        hitcell = HitCls[j];
                        if ((ElmHitCll[hitcell] > 0) && (ElmHitCll[hitcell] < cls[hitcell])) {
                            SplCls[SplInd++] = hitcell;
                        }
                        else {
                            loop_end = hitcell+cls[hitcell];
                            value = NghCounts[lab[hitcell++]];
                            for (i = hitcell; i < loop_end; i++) {
                                if (NghCounts[lab[i]] != value)
                                {
                                    SplCls[SplInd++] = HitCls[j];
                                    break;
                                }
                            }
                            if (i == loop_end) {
                                longcode = MASHCOMM(longcode, HitCls[j]);
                            }
                        }
                    }
                    
                    /* SPLITTING: SPARSE CASE */
                    if (SplInd) {
                        some_split = TRUE;
                        if (trc) {
                            if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplInd, &LongTrace_end, 1, &newtrace)) {
                                VERBOSITY(4) fprintf(outfile,"Ret0(E)\n");
                                return 0;
                            }
                        }
                        
                        /* Sorting the cells to be split */
                        sortints(SplCls, SplInd);
                        
                        for (c = 0; c < SplInd; c++) {    /* For each cell C to be split */
                            splitcell = SplCls[c];
                            splitcell_end = splitcell + cls[splitcell];
                            SplCntInd = 0;
                            if (ElmHitCll[splitcell] < cls[splitcell]) {
                                SplCnt[SplCntInd++] = 0;
                                SplPos[0] = cls[splitcell] - ElmHitCll[splitcell];
                            }
                            
                            /* According to the numbers of neighbors of C into the current cell */
                            /* compute how many vertices in C will be placed into the same new cell */
                            loop_end = splitcell + ElmHitCll[splitcell];
                            for (i = splitcell; i < loop_end; i++) {
                                value = NghCounts[HitVtx[i]];
                                if (Markers[value] != tv.mark) {
                                    Markers[value] = tv.mark;
                                    SplCnt[SplCntInd++] = value;
                                    SplPos[value] = 1;
                                }
                                else {
                                    SplPos[value]++;
                                }
                            }
                            tv.mark++;
                            
                            H_VERBOSITY fprintf(outfile,"\n        \033[1;36m SC[%d]%d(%d)\033[0m",SplCntInd,splitcell,cls[splitcell]);
                            
                            if (StackMarkers[splitcell] == tv.stackmark) {
                                H_VERBOSITY fprintf(outfile,"\033[1;36m*\033[0m");
                            }
                            if (trc) {
                                if (SplCntInd) {
                                    if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplCntInd, &LongTrace_end, 2, &newtrace)) {
                                        VERBOSITY(4) fprintf(outfile,"Ret0(F)\n");
                                        return 0;
                                    }
                                }
                            }
                            
                            /* Sort the values deriving from the previous step */
                            sortints(SplCnt,SplCntInd);
                            Part->cells += SplCntInd-1;
                            
                            H_VERBOSITY PrintNestedVects(SplPos,SplCnt,0,SplCntInd,0);
                            
                            /* Split the cell C and update the information for sizes of new cells */
                            /* Put the new cells into the stack */
                            value = SplPos[SplCnt[0]];
                            cls[splitcell+value] = cls[splitcell] - value;
                            cls[splitcell] = value;
                            if (StackMarkers[splitcell] != tv.stackmark) {
                                BigCellSize = value;
                                BigCell = splitcell;
                            }
                            SplPos[SplCnt[0]] = splitcell;
                            
                            i = splitcell+value;
                            k = 1;
                            H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",splitcell,cls[splitcell]);
                            
                            while (i < splitcell_end) {
                                value = SplPos[SplCnt[k]];
                                if (i+value < splitcell_end) {
                                    cls[i+value] = cls[i] - value;
                                }
                                cls[i] = value;
                                H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",i,cls[i]);
                                if ((StackMarkers[splitcell] != tv.stackmark) && (value > BigCellSize)) {
                                    BigCell = i;
                                    if (cls[i] == 1) {
                                        BigCellPos = CStackEnd_Size1;
                                    } else {
                                        BigCellPos = CStackEnd;
                                    }
                                    BigCellSize = cls[i];
                                }
                                SplPos[SplCnt[k]] = i;
                                if (cls[i] == 1) {
                                    CStack[CStackEnd_Size1++] = i;
                                    H_VERBOSITY fprintf(outfile," [%d]",i);
                                } else {
                                    CStack[CStackEnd--] = i;
                                    H_VERBOSITY fprintf(outfile," [%d]",i);
                                }
                                StackMarkers[i] = tv.stackmark;
                                if (tv.compstage == 1) trieref = trie_make(trieref, i, n);
                                if (tv.compstage == 2) {
                                    trieref = trie_comp(trieref, i);
                                    if (!trieref) {
                                        VERBOSITY(2) fprintf(outfile,"interr.(b%d)", Part->cells);
                                        return 0;
                                    }
                                }
                                if (trc) {
                                    if (!Trace_Check(TheLongTrace, &LongTrace_ind, i, &LongTrace_end, 0, &newtrace)) {
                                        VERBOSITY(4) fprintf(outfile,"Ret0(G)\n");
                                        return 0;
                                    }
                                }
                                i += value;
                                k++;
                            }
                            
                            H_VERBOSITY PrintNestedVects(SplPos,SplCnt,0,SplCntInd,0);
                            
                            if ((StackMarkers[splitcell] != tv.stackmark) && (BigCell != splitcell)) {
                                H_VERBOSITY fprintf(outfile,"\033[1;34m [BigCellPos: %d, %d <-> %d S]\033[0m",BigCellPos,CStack[BigCellPos],splitcell);
                                CStack[BigCellPos] = splitcell;
                                StackMarkers[BigCell] = 0;
                                StackMarkers[splitcell] = tv.stackmark;
                            }
                            
                            /* Permute elements of the cell C */
                            loop_end = splitcell + ElmHitCll[splitcell];
                            for (i = splitcell; i < loop_end; i++) {
                                value = HitVtx[i];
                                j = SplPos[NghCounts[value]]++;   /* where HitVtx[i] goes */
                                k = InvLab[value];                /* where HitVtx[i] is in lab */
                                lab[k] = lab[j];
                                lab[j] = value;
                                InvLab[value] = j;
                                InvLab[lab[k]] = k;
                                NghCounts[value] = 0;
                            }
                            
                            /* Reconstruct the cell C and update the inverse partition */
                            newcell = splitcell_end - ElmHitCll[splitcell];
                            i = newcell;
                            loop_end = newcell+cls[newcell]-1;
                            do {
                                Part->inv[i] = newcell;
                                if (i == loop_end) {
                                    newcell = i+1;
                                    if (newcell < n) loop_end = newcell+cls[newcell]-1;
                                }
                            }
                            while (++i < splitcell_end);
                            
                            if (sng) {
                                for (i = splitcell, k = 0; k < SplCntInd; i+=cls[i], k++) {
                                    if (cls[i] == 1) {
                                        Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[i]);
                                        if (newtrace) Singletons[SingInd] = i;
                                        SingInd++;
                                    }
                                }
                            }
                        }
                    }
                    
                    if (trc) {
                        if (!Trace_Check(TheLongTrace, &LongTrace_ind, CLEANUP_CODES(longcode), &LongTrace_end, 3, &newtrace)) {
                            VERBOSITY(4) fprintf(outfile,"Ret0(H)\n");
                            return 0;
                        }
                    }
                    H_VERBOSITY fprintf(outfile,"\n");
                    if (make_code) {
                        longcode_size1 = MASHNONCOMM(longcode_size1, longcode);
                        longcode = Part->cells;
                    }
                }
                else {
                    if (TheGraph[lab[currentcell]].d > n/cls[currentcell]) {
                        Sparse = FALSE;
                    }
                    else {
                        Sparse = TRUE;
                    }
                    if (Sparse) {
                        
                        H_VERBOSITY fprintf(outfile,"%5d %5d) DS", ++cc_count, Part->cells);
                        H_VERBOSITY fprintf(outfile,"\033[1;31m %d (%d)\033[0m",currentcell,cls[currentcell]);
                        H_VERBOSITY fprintf(outfile,"\033[1;35m [%d %d]\033[0m",CStackEnd_Size1,CStackEnd);
                        
                        /* Counting occurrences of neighbors of the current cell */
                        /* The list of cells with neighbors in the current cell is also built */
                        if (cls[currentcell] == n) {
                            for (i = 0; i < n; i++) {
                                NghCounts[i] = TheGraph[i].d;
                            }
                            HitCls[0] = 0;
                            HitClsInd = 1;
                        }
                        else {
                            memset(NghCounts, 0, n*sizeof(int));
                            
                            /* NEIGHCOUNT_DENSE_SPARSE_MULT */
                            HitClsInd = 0;
                            for (i = currentcell; i < currentcell_end; i++) {
                                labi = lab[i];
                                nghb =  TheGraph[labi].e;
                                for (j = weightstart; j < weightend; ++j) {
                                    k = nghb[j];
                                    (NghCounts[k])++;
                                    value = Part->inv[InvLab[k]];
                                    if (Markers[value] != tv.mark) {
                                        if (cls[value] > 1) {
                                            HitCls[HitClsInd++] = value;
                                        } else {
                                            longcode = MASHCOMM(longcode, value);
                                        }
                                        Markers[value] = tv.mark;
                                    }
                                }
                            }
                            /* End NEIGHCOUNT_DENSE_SPARSE_MULT */
                            
                        }
                        
                        tv.mark++;
                        
                        SplInd = 0;
                        for (j = 0; j < HitClsInd; j++) {
                            hitcell = HitCls[j];
                            loop_end = hitcell+cls[hitcell];
                            value = NghCounts[lab[hitcell++]];
                            for (i = hitcell; i < loop_end; i++) {
                                if (NghCounts[lab[i]] != value) {
                                    SplCls[SplInd++] = HitCls[j];
                                    break;
                                }
                            }
                            if (i == loop_end) {
                                longcode = MASHCOMM(longcode, HitCls[j]);
                            }
                        }
                        
                        /* SPLITTING: DENSE-SPARSE CASE */
                        if (SplInd) {
                            some_split = TRUE;
                            if (trc) {
                                if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplInd, &LongTrace_end, 1, &newtrace)) {
                                    VERBOSITY(4) fprintf(outfile,"Ret0(I)\n");
                                    return 0;
                                }
                            }
                            /* Sorting the cells to be split */
                            sortints(SplCls, SplInd);
                            
                            for (j = 0; j < SplInd; j++) {    /* For each cell C to be split */
                                splitcell = SplCls[j];
                                splitcell_end = splitcell+cls[splitcell];
                                SplCntInd = 0;
                                
                                H_VERBOSITY fprintf(outfile,"\n        \033[1;36m SC%d(%d)\033[0m",splitcell,cls[splitcell]);
                                
                                /* According to the numbers of neighbors of C into the current cell */
                                /* compute how many vertices in C will be placed into the same new cell */
                                for (i = splitcell; i < splitcell_end; i++) {
                                    value = NghCounts[lab[i]];
                                    if (Markers[value] != tv.mark) {
                                        Markers[value] = tv.mark;
                                        SplCnt[SplCntInd++] = value;
                                        SplPos[value] = 1;
                                    }
                                    else {
                                        SplPos[value]++;
                                    }
                                }
                                tv.mark++;
                                
                                if (trc) {
                                    if (SplCntInd) {
                                        if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplCntInd, &LongTrace_end, 2, &newtrace)) {
                                            VERBOSITY(4) fprintf(outfile,"Ret0(J)\n");
                                            return 0;
                                        }
                                    }
                                }
                                
                                /* Sort the values deriving from the previous step */
                                sortints(SplCnt, SplCntInd);
                                Part->cells += SplCntInd-1;
                                
                                /* Split the cell C and update the information for sizes of new cells */
                                /* Put the new cells into the stack */
                                
                                value = SplPos[SplCnt[0]];
                                cls[splitcell+value] = cls[splitcell] - value;
                                cls[splitcell] = value;
                                if (StackMarkers[splitcell] != tv.stackmark) {
                                    BigCellSize = value;
                                    BigCell = splitcell;
                                }
                                SplPos[SplCnt[0]] = splitcell;
                                
                                i = splitcell+value;
                                k = 1;
                                H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",splitcell,cls[splitcell]);
                                
                                while (i < splitcell_end) {
                                    value = SplPos[SplCnt[k]];
                                    if (i+value < splitcell_end) {
                                        cls[i+value] = cls[i] - value;
                                    }
                                    cls[i] = value;
                                    H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",i,cls[i]);
                                    if ((StackMarkers[splitcell] != tv.stackmark) && (value > BigCellSize)) {
                                        BigCell = i;
                                        if (cls[i] == 1) {
                                            BigCellPos = CStackEnd_Size1;
                                        } else {
                                            BigCellPos = CStackEnd;
                                        }
                                        BigCellSize = cls[i];
                                    }
                                    SplPos[SplCnt[k]] = i;
                                    if (cls[i] == 1) {
                                        CStack[CStackEnd_Size1++] = i;
                                        H_VERBOSITY fprintf(outfile," [%d]",i);
                                    } else {
                                        CStack[CStackEnd--] = i;
                                        H_VERBOSITY fprintf(outfile," [%d]",i);
                                    }
                                    StackMarkers[i] = tv.stackmark;
                                    if (tv.compstage == 1) trieref = trie_make(trieref, i, n);
                                    if (tv.compstage == 2) {
                                        trieref = trie_comp(trieref, i);
                                        if (!trieref) {
                                            VERBOSITY(2) fprintf(outfile,"interr.(c%d)", Part->cells);
                                            return 0;
                                        }
                                    }
                                    if (trc) {
                                        if (!Trace_Check(TheLongTrace, &LongTrace_ind, i, &LongTrace_end, 0, &newtrace)) {
                                            VERBOSITY(4) fprintf(outfile,"Ret0(G)\n");
                                            return 0;
                                        }
                                    }
                                    i += value;
                                    k++;
                                }
                                
                                if ((StackMarkers[splitcell] != tv.stackmark) && (BigCell != splitcell)) {
                                    H_VERBOSITY fprintf(outfile,"\033[1;34m [BigCellPos:%d, %d <-> %d]\033[0m",BigCellPos,CStack[BigCellPos],splitcell);
                                    CStack[BigCellPos] = splitcell;
                                    StackMarkers[BigCell] = 0;
                                    StackMarkers[splitcell] = tv.stackmark;
                                }
                                
                                /* Permute elements of the cell C */
                                i = splitcell;
                                do {
                                    SplCnt[SplPos[NghCounts[lab[i]]]++] = lab[i];
                                }
                                while(++i < splitcell_end);
                                
                                /* Reconstruct the cell C and update the inverse partition */
                                newcell = splitcell;
                                i = splitcell;
                                loop_end = newcell+cls[newcell]-1;
                                do {
                                    lab[i] = SplCnt[i];
                                    InvLab[lab[i]] = i;
                                    
                                    Part->inv[i] = newcell;
                                    if (i == loop_end) {
                                        newcell = i+1;
                                        if (newcell < n) loop_end = newcell+cls[newcell]-1;
                                    }
                                }
                                while (++i < splitcell_end);
                                
                                if (sng) {
                                    for (i = splitcell, k = 0; k < SplCntInd; i+=cls[i], k++) {
                                        if (cls[i] == 1) {
                                            Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[i]);
                                            if (newtrace) Singletons[SingInd] = i;
                                            SingInd++;
                                        }
                                    }
                                }
                            }
                        }
                        if (trc) {
                            if (!Trace_Check(TheLongTrace, &LongTrace_ind, CLEANUP_CODES(longcode), &LongTrace_end, 3, &newtrace)) {
                                VERBOSITY(4) fprintf(outfile,"Ret0(L)\n");
                                return 0;
                            }
                        }
                        if (make_code) {
                            longcode_size1 = MASHNONCOMM(longcode_size1, longcode);
                            longcode = Part->cells;
                        }
                        H_VERBOSITY fprintf(outfile,"\n");
                    }
                    else {
                        
                        H_VERBOSITY {
                            fprintf(outfile,"%5d %5d) DD", ++cc_count, Part->cells);
                            fprintf(outfile,"\033[1;31m %d (%d)\033[0m",currentcell,cls[currentcell]);
                            fprintf(outfile,"\033[1;35m [%d %d]\033[0m",CStackEnd_Size1,CStackEnd);
                        }
                        
                        if (cls[currentcell] == n) {
                            for (i = 0; i < n; i++) {
                                NghCounts[i] = TheGraph[i].d;
                            }
                        }
                        else {
                            memset(NghCounts, 0, n*sizeof(int));
                            
                            /* NEIGHCOUNT_DENSE_DENSE_MULT */
                            for (i = currentcell; i < currentcell_end; i++) {
                                labi = lab[i];
                                nghb = TheGraph[labi].e;
                                for (j = weightstart; j < weightend; ++j) {
                                    k = nghb[j];
                                    (NghCounts[k])++;
                                }
                            }
                            /* End NEIGHCOUNT_DENSE_DENSE_MULT */
                            
                        }
                        
                        SplInd = 0;
                        c = 0;
                        
                        while (c < n) {    /* For each cell C with size(C) > 1 */
                            c_end = c+cls[c];
                            if (cls[c] > 1) {
                                
                                /* Determine whether C must be split */
                                SplCntInd = 0;
                                value = NghCounts[lab[c]];
                                
                                for (i = c+1; i < c_end; i++) {
                                    if (NghCounts[lab[i]] != value) {
                                        SplInd++;
                                        Markers[value] = tv.mark;
                                        SplCnt[SplCntInd++] = value;
                                        SplPos[value] = i-c;
                                        do {
                                            value = NghCounts[lab[i++]];
                                            if (Markers[value] != tv.mark) {
                                                Markers[value] = tv.mark;
                                                SplCnt[SplCntInd++] = value;
                                                SplPos[value] = 1;
                                            }
                                            else {
                                                SplPos[value]++;
                                            }
                                        }
                                        while(i != c_end);
                                        break;
                                    }
                                }
                                
                                tv.mark++;
                                
                                if (SplCntInd) {
                                    some_split = TRUE;
                                    if (trc) {
                                        if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplCntInd, &LongTrace_end, 2, &newtrace)) {
                                            VERBOSITY(4) fprintf(outfile,"Ret0(M)\n");
                                            return 0;
                                        }
                                    }
                                    
                                    /* Sort the values deriving from the previous step */
                                    sortints(SplCnt, SplCntInd);
                                    Part->cells += SplCntInd-1;
                                    
                                    /* Split the cell C and update the information for sizes of new cells */
                                    /* Put the new cells into the stack */
                                    H_VERBOSITY fprintf(outfile,"\n        \033[1;36m SC%d(%d)\033[0m",c,cls[c]);
                                    
                                    value = SplPos[SplCnt[0]];
                                    cls[c+value] = cls[c] - value;
                                    cls[c] = value;
                                    if (StackMarkers[c] != tv.stackmark) {
                                        BigCellSize = value;
                                        BigCell = c;
                                    }
                                    SplPos[SplCnt[0]] = c;
                                    
                                    i = c+value;
                                    k = 1;
                                    H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",c,cls[c]);
                                    
                                    while (i < c_end) {
                                        value = SplPos[SplCnt[k]];
                                        if (i+value < c_end) {
                                            cls[i+value] = cls[i] - value;
                                        }
                                        cls[i] = value;
                                        H_VERBOSITY fprintf(outfile,"\033[1;37m %d(%d)\033[0m",i,cls[i]);
                                        if ((StackMarkers[c] != tv.stackmark) && (value > BigCellSize)) {
                                            BigCell = i;
                                            if (cls[i] == 1) {
                                                BigCellPos = CStackEnd_Size1;
                                            } else {
                                                BigCellPos = CStackEnd;
                                            }
                                            BigCellSize = cls[i];
                                        }
                                        SplPos[SplCnt[k]] = i;
                                        if (cls[i] == 1) {
                                            CStack[CStackEnd_Size1++] = i;
                                            H_VERBOSITY fprintf(outfile," [%d]",i);
                                        } else {
                                            CStack[CStackEnd--] = i;
                                            H_VERBOSITY fprintf(outfile," [%d]",i);
                                        }
                                        StackMarkers[i] = tv.stackmark;
                                        if (tv.compstage == 1) trieref = trie_make(trieref, i, n);
                                        if (tv.compstage == 2) {
                                            trieref = trie_comp(trieref, i);
                                            if (!trieref) {
                                                VERBOSITY(2) fprintf(outfile,"interr.(d%d)", Part->cells);
                                                return 0;
                                            }
                                        }
                                        if (trc) {
                                            if (!Trace_Check(TheLongTrace, &LongTrace_ind, i, &LongTrace_end, 0, &newtrace)) {
                                                VERBOSITY(4) fprintf(outfile,"Ret0(G)\n");
                                                return 0;
                                            }
                                        }
                                        i += value;
                                        k++;
                                    }
                                    
                                    if ((StackMarkers[c] != tv.stackmark) && (BigCell != c)) {
                                        H_VERBOSITY fprintf(outfile,"\033[1;34m [BigCellPos:%d, %d <-> %d]\033[0m",BigCellPos,CStack[BigCellPos],c);
                                        CStack[BigCellPos] = c;
                                        StackMarkers[BigCell] = 0;
                                        StackMarkers[c] = tv.stackmark;
                                    }
                                    
                                    /* Permute elements of the cell C */
                                    i = c;
                                    do {
                                        SplCnt[SplPos[NghCounts[lab[i]]]++] = lab[i];
                                    }
                                    while(++i < c_end);
                                    
                                    /* Reconstruct the cell C and update the inverse partition */
                                    newcell = c;
                                    i = c;
                                    loop_end = newcell+cls[newcell]-1;
                                    do {
                                        lab[i] = SplCnt[i];
                                        InvLab[lab[i]] = i;
                                        Part->inv[i] = newcell;
                                        if (i == loop_end) {
                                            newcell = i+1;
                                            if (newcell < n) loop_end = newcell+cls[newcell]-1;
                                        }
                                    }
                                    while (++i < c_end);
                                    
                                    if (sng) {
                                        for (i = c; i < c_end; i+=cls[i]) {
                                            if (cls[i] == 1) {
                                                Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[i]);
                                                
                                                if (newtrace) Singletons[SingInd] = i;
                                                SingInd++;
                                            }
                                        }
                                    }
                                }
                            }
                            c = c_end;
                        }
                        
                        /* SPLITTING: DENSE-DENSE CASE */
                        if (trc) {
                            if (SplInd) {
                                if (!Trace_Check(TheLongTrace, &LongTrace_ind, SplInd, &LongTrace_end, 1, &newtrace)) {
                                    VERBOSITY(4) fprintf(outfile,"Ret0(O)\n");
                                    return 0;
                                }
                            }
                            
                            if (!Trace_Check(TheLongTrace, &LongTrace_ind, CLEANUP_CODES(longcode), &LongTrace_end, 3, &newtrace)) {
                                VERBOSITY(4) fprintf(outfile,"Ret0(P)\n");
                                return 0;
                            }
                        }
                        
                        if (make_code) {
                            longcode_size1 = MASHNONCOMM(longcode_size1, longcode);
                            longcode = Part->cells;
                        }
                        H_VERBOSITY fprintf(outfile,"\n");
                    }
                }
            }
        }
        while (weightend < currcell_deg);
        
        if (!some_split) {
            no_split_c++;
        }
        
        if (mrf && ExpathLevel && (next_target < n)) {
            right_cell = FALSE;
            switch (mrf) {
                case 0:
                    break;
                case 1:  /* Random individualization */
                    if (
                        (no_split_c > max_no_split) &&
                        (Part->inv[next_target] == next_target) &&
                        (Part->cls[next_target] == next_target_sz))
                    {
                        indiv_vtx = Cand->lab[next_target+KRAN(next_target_sz)];
                        if (Part->cells == ExpathLevel->trace_info) {
                            right_cell = TRUE;
                        }
                    }
                    if (!right_cell) {
                        if (
                            THESTACKISEMPTY
                            && (Part->cells < tv.finalnumcells)
                            )
                        {
                            indiv_vtx = Cand->lab[Part->inv[next_target]+KRAN(Part->cls[Part->inv[next_target]])];
                            right_cell = TRUE;
                        }
                    }
                    break;
                case 2:  /* Repeat individualization */
                    if (no_split_c > max_no_split) {
                        cell_of_indivtx = Part->inv[InvLab[ExpathLevel->indvtx]];
                        if (
                            Part->cls[cell_of_indivtx] == next_target_sz)
                        {
                            indiv_vtx = ExpathLevel->indvtx;
                            ExpathLevel->trace_info = Part->cells;
                            ExpathLevel->tgtcell = next_target = cell_of_indivtx;
                            right_cell = TRUE;
                        }
                    }
                    if (!right_cell) {
                        if (
                            THESTACKISEMPTY
                            && (Part->cells < tv.finalnumcells)
                            )
                        {
                            indiv_vtx = ExpathLevel->indvtx;
                            ExpathLevel->trace_info = Part->cells;
                            right_cell = TRUE;
                        }
                    }
                    break;
                case 3:  /* Indexed individualization first individualization */
                    if (
                        (no_split_c > max_no_split) &&
                        ((next_target == 0) || (Part->inv[next_target] == next_target)) &&
                        (Part->cls[next_target] == next_target_sz))
                    {
                        indiv_vtx = tv.cctcell[next_target+ExpathLevel->index];
                        if (Part->cells == ExpathLevel->trace_info) {
                            right_cell = TRUE;
                        }
                    }
                    if (!right_cell) {
                        if (
                            (tv.explev_done >= ExpathLevel->level) &&
                            THESTACKISEMPTY
                            && (Part->cells < tv.finalnumcells)
                            )
                        {
                            indiv_vtx = tv.cctcell[Part->inv[next_target]+ExpathLevel->index];
                            right_cell = TRUE;
                        }
                    }
                    
                    break;
                case 4:  /* Indexed individualization */
                    while (TRUE) {
                        right_cell = FALSE;
                        if (
                            (no_split_c > max_no_split) &&
                            ((next_target == 0) || (Part->inv[next_target] == next_target)) &&
                            (Part->cls[next_target] == next_target_sz))
                        {
                            indiv_vtx = tv.cctcell[next_target+ExpathLevel->index];
                            if (Part->cells == ExpathLevel->trace_info) {
                                right_cell = TRUE;
                            }
                        }
                        if (!right_cell) {
                            if (
                                (tv.explev_done >= ExpathLevel->level) &&
                                THESTACKISEMPTY
                                && (Part->cells < tv.finalnumcells)
                                )
                            {
                                indiv_vtx = tv.cctcell[Part->inv[next_target]+ExpathLevel->index];
                                right_cell = TRUE;
                            }
                        }
                        if (right_cell) {
                            if (AutMarkers[tv.NextLev_orbit[indiv_vtx]] == tv.autmark) {
                                (ExpathLevel->index)++;
                            } else {
                                AutMarkers[tv.NextLev_orbit[indiv_vtx]] = tv.autmark;
                                break;
                            }
                        } else {
                            break;
                        }
                    }
                    break;
                default:
                    break;
            }
            
            if (right_cell) {
                no_split_c = 0;
                aux_target = Part->inv[InvLab[indiv_vtx]];
                
                //                if (Part->cls[aux_target] > 1) {
                if (make_code) {
                    Cand->code = CLEANUP_CODES(longcode_size1);
                }
                tv.indiv_count++;
                Individualize(Part, Cand, indiv_vtx, aux_target, 3);
                IndivLevel = ExpathLevel;
                aux_target += Part->cls[aux_target];
                CStack[CStackEnd_Size1++] = aux_target;
                StackMarkers[aux_target] = tv.stackmark;
                H_VERBOSITY fprintf(outfile," [%d]",aux_target);
                //                }
                
                if (ExpathLevel->next) {
                    ExpathLevel = ExpathLevel->next;
                    if (ExpathLevel->level >= tv.explev_done) {
                        next_target = n;
                        next_target_sz = 0;
                    } else {
                        next_target = ExpathLevel->tgtcell;
                        next_target_sz = ExpathLevel->tgtsize;
                    }
                    if (ExpathLevel->level >= NextLevel->first_expath_lgh-1) {
                        max_no_split = NAUTY_INFINITY;
                    }
                } else {
                    next_target = n;
                    next_target_sz = 0;
                }
            }
        }
        
    }
    /* end CStack loop */
    
    tv.augmented_cells = Part->cells - tv.augmented_cells;
    
    if ((make_code >= 3) && (make_code <= 5)) {
        Cand->code = CLEANUP_CODES(longcode_size1);
        Cand->refcode = longcode_size1;
        VERBOSITY(2) {
            if (color && (Part->cells < tv.finalnumcells)) {
                fprintf(outfile,"{N%d-K%d-C\033[0;35m%d\033[0m-L%d/%d}", Cand->name, Cand->code, Part->cells, NextLevel->level+tv.indiv_count, TCellLevel->level);
            } else {
                fprintf(outfile,"{N%d-K%d-C%d-L%d} ", Cand->name, Cand->code, Part->cells, NextLevel->level+tv.indiv_count);
            }
        }
    } else {
        switch (make_code) {
            case 6:
                Part->code = Cand->code = CLEANUP_CODES(longcode_size1);
                Part->refcode = Cand->refcode = longcode_size1;
                break;
            case 7: /* refinement */
                Cand->code = CLEANUP_CODES(longcode_size1);
                Cand->refcode = longcode_size1;
                break;
                
            default:
                break;
        }
    }
    
    if (!trc) {
        VERBOSITY(4) fprintf(outfile,"Ret0(Z)\n");
        return 1;
    }
    
    if (newtrace) {
        if (!NextLevel->part) {
            NextLevel->part = NewPartition(n);
            NextLevel->liststart = NextLevel->listend = NULL;
            NextLevel->listcounter = 0;
        }
        if (sng) NextLevel->singend = SingInd;
        NextLevel->longtrace_end =  LongTrace_ind;
        NextLevel->longtrace_expath_end = LongTrace_ind;
        return 2;
    }
    else {
        if (LongTrace_ind < LongTrace_end) {
            VERBOSITY(4) fprintf(outfile,"Ret0(Q)\n");
            return 0;
        }
        
        if (Cand->refcode > NextLevel->part->refcode) {
            return 2;
        } else {
            if (Cand->refcode < NextLevel->part->refcode) {
                VERBOSITY(4) fprintf(outfile,"Ret0(R)\n");
                return 0;
            }
        }
        return 1;
    }
}

void Traces_refine_WL2(Candidate *Cand, int n, Partition *Part, int Lv) {
    int i, j;
    int csize, cend;
    
    Candidate *ThisCand, *InputCand;
    Partition *ThisPart, *InputPart;
    
    ThisPart = NewPartition(n);
    InputPart = NewPartition(n);
    CopyPart(InputPart, Part, n);
    ThisCand = NewCandidate(n, &GarbList, TRUE);
    InputCand = NewCandidate(n, &GarbList, TRUE);
    CopyCand(InputCand, Cand, n, NULL, NULL);
    
    VERB_PRINT("REF_WL2",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return;
    }
    
    DYNALLSTAT(int, WL2Codes, WL2Codes_sz);
    DYNALLOC1(int, WL2Codes, WL2Codes_sz, n, "refine_WL2");
    
    j=0;
    while (j<n) {
        csize = InputPart->cls[j];
        cend = j+csize;
        for (i=j; i<cend; i++) {
            CopyCand(ThisCand, InputCand, n, NULL, NULL);
            CopyPart(ThisPart, InputPart, n);
            fprintf(outfile,"ind Cand->lab[%d]: %d,",i,Cand->lab[i]);
            
            Individualize(ThisPart, ThisCand, Cand->lab[i], j, 0);
            tv.options->defaultptn = FALSE;
            
            Traces_refine(ThisCand,
                          ThisPart,
                          n,
                          n, /* int targetcell (n=notargetcell) */
                          0, /* int num_indv */
                          j, /* int startcode */
                          7,  /* int make_code */
                          FALSE, /* boolean trc */
                          FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                          FALSE  /* boolean sng */
                          );
            
            WL2Codes[i] = ThisCand->code;
            fprintf(outfile," code : %d\n",ThisCand->code);
        }
        sort2ints(WL2Codes+j,Cand->lab+j,csize);
        fprintf(outfile,"--------------------\n");
        j = cend;
    }
    
    Cand->singcode = 0;
    Part->cells = 0;
    j=0;
    for (i = 0; i < n; i++) {
        Part->inv[i] = j;
        Cand->invlab[Cand->lab[i]] = i;
        if ((i+1 == n) || (WL2Codes[i] != WL2Codes[i+1])) {
            Part->cls[j] = i-j+1;
            if (Part->cls[j] == 1) {
                Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[j]);
            }
            Part->cells++;
            fprintf(outfile,"i: %d, j: %d, cells: %d\n",i,j,Part->cells);
            j = i+1;
        }
    }
    DYNFREE(WL2Codes, WL2Codes_sz);
    Free_Part(ThisPart);
    Free_Part(InputPart);
    Free_Cand(ThisCand);
    Free_Cand(InputCand);
    return;
}

void refine_tr(sparsegraph *sg, int *lab, int *ptn, int *numcells, int *code, TracesOptions *options_arg) {
    
    const int n = sg->nv;
    
    int i, j, ord;
    Partition *CurrPart;
    Candidate *CurrCand;
    start_time = clock();
    
    num_codes = minint(sg->nde,32768)/2;
    
    if (n > (NAUTY_INFINITY-2))
    {
        fprintf(ERRFILE, "Traces: need n <= %d, but n=%d\n\n",
                NAUTY_INFINITY-2, n);
        return;
    }
    
    Allocate_Refine_Structures(n);
    
    tv.options = options_arg;
    tv.mark = tv.stackmark = NAUTY_INFINITY-1;
    tv.maxdeg = 0;
    tv.mindeg = n;
    tv.compstage = 0;
    
    if (tv.options->verbosity > 9) {
        tv.options->verbosity = tv.options->verbosity % 10;
        tv.options->hidden_verbosity = 1;
    } else {
        tv.options->hidden_verbosity = 0;
    }
    
    outfile = (tv.options->outfile == NULL ? stdout : tv.options->outfile);
    VERB_PRINT("REF_TR",3,FALSE)
    
    for (i = 0; i < n; i++) {
        IDENTITY_PERM[i] = i;
    }
    
    copy_sg_structure(&read_graph, sg);
    
    tv.graph = &read_graph;
    if (tv.options->weighted) {
        tv.graph->w = malloc(tv.graph->wlen*sizeof(int));
        if (tv.graph->w == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
        memcpy(tv.graph->w, sg->w, tv.graph->wlen*sizeof(int));
    }
    memcpy(tv.graph->e, sg->e, tv.graph->elen*sizeof(int));
    
    for (i=0; i<n; i++) {
        TheGraph[i].d = sg->d[i];
        if (TheGraph[i].d > tv.maxdeg) {
            tv.maxdeg = TheGraph[i].d;
        }
        if (TheGraph[i].d < tv.mindeg) {
            tv.mindeg = TheGraph[i].d;
        }
        TheGraph[i].e = tv.graph->e + sg->v[i];
        if (sg->w)
            TheGraph[i].w = tv.graph->w + sg->v[i];
        else
            TheGraph[i].w = NULL;
        TheGraph[i].one = FALSE;
    }
    
    ord = 0;
    
    /*----------- WEIGHTS --------------*/
    if (tv.options->weighted) {
        WeightCodes(n, sg->nde);
        fprintf(outfile, "TrieClass_ref\n");
        ord = trie_classify(n);
    }
    /*----------------------------------*/
    
    if ((tv.maxdeg == tv.mindeg) && (ord == 0)) ti.regular = TRUE; else ti.regular = FALSE;
    
    /* The graph is sparse? */
    if (sg->nde < n || sg->nde / n < n / (sg->nde / n)) {
        ti.thegraphisparse = TRUE;
    }
    else {
        ti.thegraphisparse = FALSE;
    }
    
    /* Initialize candidate, partition, cells, orbits */
    CurrCand = NewCandidate(n, &GarbList, TRUE);
    CurrPart = NewPartition(n);
    memset(CurrPart->inv, 0, n*sizeof(int));
    
    CurrCand->singcode = 0;
    
    if (ti.regular) {
        memcpy(CurrCand->lab, lab, n*sizeof(int));
        CurrPart->cells = 0;
        j = 0;
        for (i = 0; i < n; i++) {
            if (j) CurrPart->inv[i] = j;
            CurrCand->invlab[CurrCand->lab[i]] = i;
            if (!ptn[i]) {
                CurrPart->cls[j] = i-j+1;
                if (CurrPart->cls[j] == 1) {
                    CurrCand->singcode = MASHCOMM(CurrCand->singcode, CurrCand->lab[j]);
                }
                CurrPart->cells++;
                j = i+1;
            }
        }
    } else {
        if (tv.options->weighted) {
            CurrPart->cells = traces_classify_vertices (n, lab, ptn, CurrCand, CurrPart, WeightsSeq);
        }
        else {
            CurrPart->cells = traces_classify_vertices (n, lab, ptn, CurrCand, CurrPart, sg->d);
        }
    }
    
    /* Refinement */
    Traces_refine(CurrCand,
                  CurrPart,
                  n,
                  n, /* int targetcell (n=notargetcell) */
                  0, /* int num_indv */
                  CurrPart->code, /* int startcode */
                  7,  /* int make_code */
                  FALSE, /* boolean trc */
                  FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                  FALSE  /* boolean sng */
                  );
    
    for (i = CurrPart->cls[0]; i < n; i+=CurrPart->cls[i]) {
        ptn[i-1] = 0;
    }
    ptn[n-1] = 0;
    
    memcpy(lab, CurrCand->lab, n*sizeof(int));
    *code = CurrCand->code;
    *numcells = CurrPart->cells;
    
    Free_Cand(CurrCand);
    Free_Part(CurrPart);
    
    if (tv.graph != sg) {
        SG_FREE(read_graph);
    }
    
#if !MAXN
    DYNFREE(CStack, CStack_sz);
    DYNFREE(IDENTITY_PERM, IDENTITY_PERM_sz);
    DYNFREE(Markers, Markers_sz);
    DYNFREE(MarkHitVtx, MarkHitVtx_sz);
    DYNFREE(TreeMarkers, TreeMarkers_sz);
    DYNFREE(NghCounts, NghCounts_sz);
    DYNFREE(Singletons, Singletons_sz);
    DYNFREE(SplPos, SplPos_sz);
    DYNFREE(SplCls, SplCls_sz);
    DYNFREE(SplCnt, SplCnt_sz);
    DYNFREE(StackMarkers, StackMarkers_sz);
    DYNFREE(TheLongTrace, TheLongTrace_sz);
    DYNFREE(WeightsSeq, WeightsSeq_sz);
    DYNFREE(WorkArray1, WorkArray1_sz);
    DYNFREE(WorkArray2, WorkArray2_sz);
    DYNFREE(WorkArray3, WorkArray3_sz);
    DYNFREE(WorkArray4, WorkArray4_sz);
    DYNFREE(WorkArray5, WorkArray5_sz);
    DYNFREE(TreeStack, TreeStack_sz);
    DYNFREE(Levels, Levels_sz);
    DYNFREE(TrieArray, TrieArray_sz);
    DYNFREE(TheGraph, TheGraph_sz);
#endif
}

void Add_to_nextlevel (Candidate *NextCand, int n) {
    struct Candidate *L;
    
    VERB_PRINT("ANL",3,FALSE)
    VERBOSITY(3) {
        fprintf(outfile,"(%d) ",NextCand->name);
    }
    
    if (NextLevel->listend) {
        (NextLevel->listend)->next = NewCandidate(n, &GarbList, TRUE);
        if ((tv.compstage < 2) && (NextLevel->listcounter <= (NAUTY_INFINITY-2))) NextLevel->listcounter++;
        L = NextLevel->listend = (NextLevel->listend)->next;
    }
    else {
        NextLevel->liststart = NewCandidate(n, &GarbList, TRUE);
        if (tv.compstage < 2) NextLevel->listcounter = 1;
        L = NextLevel->listend = NextLevel->liststart;
    }
    
    CopyCand(L, NextCand, n, NULL, NULL);
    AddCodes_to_nextlevel(L);
}

void AddCodes_to_nextlevel (Candidate *L) {
    struct Candidate *E;
    
    VERB_PRINT("ACNL",3,FALSE)
    VERBOSITY(3) {
        fprintf(outfile,"(%d %d) ",L->name, L->code);
    }
    E = CodeArray[L->code].codEND;
    if (E) {
        E->next_samecode = L;
    } else {
        CodeArray[L->code].codFST = L;
    }
    CodeArray[L->code].codEND = L;
    
    E = CodeArray[CLEANUP_CODES(L->singcode)].sinEND;
    if (E) {
        E->next_samesingcode = L;
    } else {
        CodeArray[CLEANUP_CODES(L->singcode)].sinFST = L;
    }
    CodeArray[CLEANUP_CODES(L->singcode)].sinEND = L;
}

boolean Adjust_not_minimal_in_orbits(Candidate *CurrCand, int gom_level, int n) {
    int j, i1, j2;
    searchtrie *TreeNode, *TreeNode1, *TreeNode2;
    TracesLevels *AuxLevel;
    boolean newindex;
    
    VERB_PRINT("ADJ",3,FALSE)
    
    newindex = FALSE;
    AuxLevel = RootLevel;
    while (AuxLevel) {
        if (AuxLevel->level == gom_level+1) {
            break;
        }
        AuxLevel = AuxLevel->next;
    }
    TreeNode = CurrCand->stnode;
    j2 = CurrCand->lab[AuxLevel->tgtpos];
    i1 = tv.currorbit[j2];
    for (j=0; j < tv.nfix - gom_level; j++) {
        TreeNode = TreeNode->father;
    }
    TreeNode1 = TreeNode->first_child;
    while (TreeNode1) {
        if (TreeNode1->vtx == i1) {
            break;
        }
        TreeNode1 = TreeNode1->next_sibling;
    }
    if (TreeNode1) {
        while (TreeNode1->goes_to) {
            TreeNode1 = TreeNode1->goes_to;
        }
        TreeNode2 = TreeNode->first_child;
        while (TreeNode2->vtx != j2) {
            TreeNode2 = TreeNode2->next_sibling;
        }
        if ((TreeNode1 != TreeNode2) && !TreeNode2->goes_to) {
            TreeNode1->index += TreeNode2->index;
            TreeNode2->goes_to = TreeNode1;
            newindex = TRUE;
        }
        ti.minimalinorbits = FALSE;
    }
    else {
        VERB_TIME_MINUS(2,tvc.schreier2);
        tv.currorbit = getorbits(fix, tv.nfix, gpB, &gensB, n);
        VERB_TIME_PLUS(2,tvc.schreier2);
    }
    return newindex;
}

void Allocate_Traces_Structures(int n) {
#if !MAXN
    DYNALLOC1(int, BreakSteps, BreakSteps_sz, n, "Traces_BreakSteps");
    DYNALLOC1(int, CurrOrbSize, CurrOrbSize_sz, n, "Traces_CurrOrbSize");
    DYNALLOC1(boolean, Factorials, Factorials_sz, n, "Traces_Factorials");
    DYNALLOC1(int, fix, fix_sz, n, "Traces_fix");
    DYNALLOC1(int, MultRefCells, MultRefCells_sz, n, "Traces_MultRefCells");
    DYNALLOC1(int, OrbSize, OrbSize_sz, n, "Traces_OrbSize");
    DYNALLOC1(int, TempOrbList, TempOrbList_sz, n, "Traces_TempOrbList");
    DYNALLOC1(int, RefCells, RefCells_sz, n, "Traces_RefCells");
    DYNALLOC1(int, Singletons, Singletons_sz, n, "Traces_Singletons");
    DYNALLOC1(int, TheLongTrace, TheLongTrace_sz, 5*n, "Traces_TheLongTrace");
    DYNALLOC1(int, TEMPLAB, TEMPLAB_sz, n, "Traces_TEMPLAB");
    DYNALLOC1(int, TEMPINVLAB, TEMPINVLAB_sz, n, "Traces_TEMPINVLAB");
    DYNALLOC1(Codes, CodeArray, CodeArray_sz, num_codes, "Traces_CodeArray");
    DYNALLOC1(int, Work_Array, Work_Array_sz, n, "Traces_WorkArray");
    DYNALLOC1(int, WorkArray0, WorkArray0_sz, n, "Traces_WorkArray0");
    DYNALLOC1(int, WorkArray4, WorkArray4_sz, n, "Traces_WorkArray4");
    DYNALLOC1(int, WorkArray6, WorkArray6_sz, n, "Traces_WorkArray6");
    DYNALLOC1(int, WorkArray7, WorkArray7_sz, n, "Traces_WorkArray7");
    DYNALLOC1(TracesLevels*, Levels, Levels_sz, n+2, "Traces_Spine");
    DYNALLOC1(set, active_nghs, active_nghs_sz, SETWORDSNEEDED(n), "active_nghs");
    DYNALLOC1(trie*, TrieArray, TrieArray_sz, n, "Traces_TrieArray");
    memset(TrieArray,0,TrieArray_sz*sizeof(trie*));
#endif
#define CurrRefCells RefCells
    return;
}

void Allocate_Refine_Structures(int n) {
#if !MAXN
    DYNALLOC1(int, AutMarkers, AutMarkers_sz, n, "Traces_AutMarkers");
    DYNALLOC1(int, AUTPERM, AUTPERM_sz, n, "Traces_Autperm");
    DYNALLOC1(int, CStack, CStack_sz, n+1, "refine_tr");
    DYNALLOC1(int, IDENTITY_PERM, IDENTITY_PERM_sz, n, "refine_tr");
    DYNALLOC1(int, Markers, Markers_sz, n, "refine_tr");
    DYNALLOC1(int, MarkHitVtx, MarkHitVtx_sz, n, "refine_tr");
    DYNALLOC1(int, NghCounts, NghCounts_sz, n, "refine_tr");
    DYNALLOC1(int, SplPos, SplPos_sz, n, "refine_tr");
    DYNALLOC1(int, SplCls, SplCls_sz, n, "refine_tr");
    DYNALLOC1(int, SplCnt, SplCnt_sz, n, "refine_tr");
    DYNALLOC1(int, StackMarkers, StackMarkers_sz, n, "refine_tr");
    DYNALLOC1(int, WeightsSeq, WeightsSeq_sz, n, "refine_tr");
    DYNALLOC1(int, WorkArray1, WorkArray1_sz, n, "refine_tr");
    DYNALLOC1(int, WorkArray2, WorkArray2_sz, n, "refine_tr");
    DYNALLOC1(int, WorkArray3, WorkArray3_sz, n, "refine_tr");
    DYNALLOC1(int, WorkArray5, WorkArray5_sz, n, "refine_tr");
    DYNALLOC1(int, TEMPLAB, TEMPLAB_sz, n, "Traces_TEMPLAB");
    DYNALLOC1(pair, PrmPairs, PrmPairs_sz, n, "Traces_PrmPairs");
    DYNALLOC1(grph_strct, TheGraph, TheGraph_sz, n, "refine_tr");
    DYNALLOC1(trie*, TrieArray, TrieArray_sz, n, "Traces_TrieArray");
    memset(TrieArray,0,TrieArray_sz*sizeof(trie*));
#endif
    
#define HitCls WorkArray2
#define HitVtx WorkArray3
#define ElmHitCll WorkArray5
    return;
}

void Allocate_Preproc_Structures(int n) {
#if !MAXN
    DYNALLOC1(boolean, Diff, Diff_sz, n, "Traces_Diff");
    DYNALLOC1(int, OrbList, OrbList_sz, n, "Traces_OrbList");
    DYNALLOC1(int, TreeStack, TreeStack_sz, n, "refine_tr");
    DYNALLOC1(int, TreeMarkers, TreeMarkers_sz, n, "refine_tr");
#endif
    return;
}

int Check_degree_one(sparsegraph *sg, Candidate *Cand, Partition *Part, int n) {
    
    int i;
    
    for (i=0; i<n; i += Part->cls[i]) {
        if (sg->d[Cand->lab[i]] == 1) {
            return TRUE;
        }
    }
    return FALSE;
}

int CheckForAutomorphisms(Candidate *CurrCand, Candidate *NextCand,
                          int m, int n, Partition* Part) {
    Candidate *CheckAutList;
    int i, j, k, tgt_level, numtemporbits;
    int temp, tmp, arg, arg1, val, val1;
    searchtrie *TrieCandFrom, *TrieCheckFrom;
    TracesLevels *TempLevel;
    int this_level;
    
    VERB_PRINT("CFA",3,FALSE)
    
    temp = 0;
    tv.gotonode = NULL;
    tvc.conta6++;
    
    this_level = NextCand->level;
    CheckAutList = CodeArray[NextCand->code].codFST;
    
    while (CheckAutList) {
        if (CheckAutList->do_it && (CheckAutList->refcode == NextCand->refcode) &&
            lookup(CheckAutList->stnode) && (CheckAutList->name != NextCand->name) && (CheckAutList != CurrCand)) {
            SETMARK(Markers, tv.mark)
            if (Part->cells == n) {
                if (tv.permInd) ResetAutom(tv.permInd, n);
                for (i = 0; i < n; i++) {
                    arg = NextCand->lab[i];
                    val = CheckAutList->lab[i];
                    SETPAIRSAUT(arg, val)
                }
            }
            else {
                if (tv.permInd) ResetAutom(tv.permInd, n);
                SETMARK(CellMarkers1, tv.markcell1)
                SETMARK(CellMarkers2, tv.markcell2)
                for (i=0; i<n; i+=Part->cls[i]) {
                    if (Part->cls[i] == 1) {
                        arg = NextCand->lab[i];
                        val = CheckAutList->lab[i];
                        SETPAIRSAUT(arg, val)
                        if (tv.preprocessed && Diff[arg])
                            MakeTree(arg, val, tv.input_graph, n, TRUE);
                    }
                    else {
                        k = i;
                        for (j=i; j<i+Part->cls[i]; j++) {
                            arg = arg1 = NextCand->lab[j];
                            if (CellMarkers1[arg] != tv.markcell1) {
                                CellMarkers1[arg] = tv.markcell1;
                                while ((CellMarkers2[CheckAutList->lab[k]] == tv.markcell2) && (k < i+Part->cls[i])) {
                                    k++;
                                }
                                if (k < i+Part->cls[i]) {
                                    val = val1 = CheckAutList->lab[k];
                                    CellMarkers2[val] = tv.markcell2;
                                    SETPAIRSAUT(arg, val)
                                    if (tv.preprocessed && Diff[arg])
                                        MakeTree(arg, val, tv.input_graph, n, TRUE);
                                    tmp = FirstNeighbour(arg, NextCand, Part, CellMarkers1, tv.markcell1, &arg, n);
                                    if (tmp) {
                                        CellMarkers1[arg] = tv.markcell1;
                                        tmp = FirstNeighbour(val, CheckAutList, Part, CellMarkers2, tv.markcell2, &val, n);
                                        CellMarkers2[val] = tv.markcell2;
                                        SETPAIRSAUT(arg, val)
                                        if (tv.preprocessed && Diff[arg])
                                            MakeTree(arg, val, tv.input_graph, n, TRUE);
                                        while (tmp) {
                                            tmp = NextNeighbour(arg, NextCand, Part, CellMarkers1, tv.markcell1, &arg, n);
                                            if (tmp) {
                                                CellMarkers1[arg] = tv.markcell1;
                                                tmp = NextNeighbour(val, CheckAutList, Part, CellMarkers2, tv.markcell2, &val, n);
                                                if (tmp) {
                                                    CellMarkers2[val] = tv.markcell2;
                                                    SETPAIRSAUT(arg, val)
                                                    if (tv.preprocessed && Diff[arg])
                                                        MakeTree(arg, val, tv.input_graph, n, TRUE);
                                                }
                                            }
                                        }
                                        arg = arg1;
                                        val = val1;
                                        do {
                                            tmp = NextNeighbour(arg, NextCand, Part, CellMarkers1, tv.markcell1, &arg, n);
                                            if (tmp) {
                                                CellMarkers1[arg] = tv.markcell1;
                                                tmp = NextNeighbour(val, CheckAutList, Part, CellMarkers2, tv.markcell2, &val, n);
                                                if (tmp) {
                                                    CellMarkers2[val] = tv.markcell2;
                                                    SETPAIRSAUT(arg, val)
                                                    if (tv.preprocessed && Diff[arg])
                                                        MakeTree(arg, val, tv.input_graph, n, TRUE);
                                                }
                                            }
                                        } while (tmp);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            
            if (isautom_swg_pair((graph*)tv.input_graph, AUTPERM, tv.options->digraph, m, n)) {
                if (!findperm(gensB, AUTPERM, n)) {
                    VERB_TIME_MINUS(2,tvc.schreier3);
                    addgenerator(&gpB, &gensB, AUTPERM, n);
                    VERB_TIME_PLUS(2,tvc.schreier3);
                    VERBOSITY(2) {
                        if (color) {
                            fprintf(outfile, "\033[0;31m[A(%d,%d)]\033[0m ", CheckAutList->level, CheckAutList->name);
                        } else {
                            fprintf(outfile, "[A(%d,%d)] ", CheckAutList->level, CheckAutList->name);
                        }
                    }
                    tv.stats->numgenerators++;
                    orbjoin_sp_perm(tv.orbits, AUTPERM, OrbList, n, &tv.stats->numorbits);
                    ti.thegrouphaschanged = TRUE;
                    ti.identitygroup = FALSE;
                    if (tv.options->writeautoms) {
                        VERBOSITY(2) fprintf(outfile, "\n");
                    }
                    if (tv.options->writeautoms) {
                        fprintf(outfile, "Gen(A) #%d: ", tv.stats->numgenerators);
                        writeperm(outfile, AUTPERM, tv.options->cartesian, tv.options->linelength, n);
                    }
                    if (tv.options->userautomproc) {
                        (*tv.options->userautomproc)(tv.stats->numgenerators, AUTPERM, n);
                    }
                }
                else {
                    VERBOSITY(2) {
                        if (color) {
                            fprintf(outfile, "\033[0;31m[A*(%d,%d)]\033[0m ", CheckAutList->level, CheckAutList->name);
                        } else {
                            fprintf(outfile, "[A*(%d,%d)] ", CheckAutList->level, CheckAutList->name);
                        }
                    }
                }
                TrieCandFrom = NULL;
                TrieCheckFrom = CheckAutList->stnode;
                
                if (CurrCand->stnode->level <= 1) {
                    tgt_level = CurrCand->stnode->level + 1;
                    while (TrieCheckFrom->level > tgt_level) {
                        TrieCheckFrom = TrieCheckFrom->father;
                    }
                }
                else {
                    if (this_level <= TrieCheckFrom->level) {
                        tgt_level = this_level;
                        while (TrieCheckFrom->level != tgt_level) {
                            TrieCheckFrom = TrieCheckFrom->father;
                        }
                    }
                    else {
                        TrieCandFrom = CurrCand->stnode;
                        tgt_level = TrieCheckFrom->level;
                        while (TrieCandFrom->level != tgt_level) {
                            TrieCandFrom = TrieCandFrom->father;
                        }
                    }
                }
                if (TrieCandFrom) {
                    while (TrieCandFrom->father != TrieCheckFrom->father) {
                        TrieCandFrom = TrieCandFrom->father;
                        TrieCheckFrom = TrieCheckFrom->father;
                    }
                }
                else {
                    if ((TrieCheckFrom->level > 1) && (TrieCheckFrom->father != CurrCand->stnode)) {
                        TrieCandFrom = CurrCand->stnode;
                        TrieCheckFrom = TrieCheckFrom->father;
                        while (TrieCandFrom->father != TrieCheckFrom->father) {
                            TrieCandFrom = TrieCandFrom->father;
                            TrieCheckFrom = TrieCheckFrom->father;
                        }
                    }
                }
                
                while (TrieCheckFrom->goes_to) {
                    TrieCheckFrom = TrieCheckFrom->goes_to;
                }
                
                TempLevel = RootLevel;
                for (temp=1; temp<=this_level; temp++) {
                    TempLevel = TempLevel->next;
                    if (CheckAutList->lab[TempLevel->tgtpos] != NextCand->lab[TempLevel->tgtpos]) {
                        break;
                    }
                }
                
                if (temp == this_level) {
                    if (TempOrbits) {
                        for (j=0; j<tv.permInd; j++) {
                            orbjoin_sp_pair(TempOrbits, TempOrbList, n,
                                            PrmPairs[j].arg, PrmPairs[j].val, &numtemporbits);
                        }
                    } else {
                        orbjoin(tv.currorbit, AUTPERM, n);
                    }
                }
                
                if (CheckAutList->lab[TempLevel->tgtpos] >= NextCand->lab[TempLevel->tgtpos]) {
                    CheckAutList->do_it = FALSE;
                    if (TrieCandFrom) {
                        TrieCandFrom->index += TrieCheckFrom->index;
                        tv.newindex = 0;
                        TrieCheckFrom->goes_to = TrieCandFrom;
                        VERBOSITY(4) Print_Index(TrieCandFrom,1);
                    }
                    else {
                        if (CurrCand->stnode->level > 1) {
                            tv.newgotonode = TrieCheckFrom;
                            tv.newindex = TrieCheckFrom->index;
                        }
                        else {
                            tv.newgotonode = NULL;
                            tv.newindex = 0;
                        }
                    }
                }
                else {
                    if (TrieCandFrom) {
                        TrieCheckFrom->index += TrieCandFrom->index;
                        TrieCandFrom->goes_to = TrieCheckFrom;
                        VERBOSITY(4) Print_Index(TrieCheckFrom,2);
                    }
                    else {
                        TrieCheckFrom->index++;
                        VERBOSITY(4) Print_Index(TrieCheckFrom,3);
                    }
                    NextCand->do_it = FALSE;
                }
                return temp;
            }
        }
        CheckAutList = CheckAutList->next_samecode;
    }
    return FALSE;
}

int CheckForAutomorphisms2(Candidate *NextCand, int m, int n, Partition* Part) {
    Candidate *CheckAutList;
    int i, j, k;
    int tmp, arg, arg1, val, val1;
    
    VERB_PRINT("CFA2",3,FALSE)
    
    tvc.conta6++;
    CheckAutList = CodeArray[NextCand->code].codFST;
    
    while (CheckAutList) {
        if (CheckAutList->do_it && (CheckAutList->refcode == NextCand->refcode)) {
            SETMARK(Markers, tv.mark)
            if (Part->cells == n) {
                if (tv.permInd) ResetAutom(tv.permInd, n);
                for (i = 0; i < n; i++) {
                    arg = NextCand->lab[i];
                    val = CheckAutList->lab[i];
                    SETPAIRSAUT(arg, val)
                }
            }
            else {
                if (tv.permInd) ResetAutom(tv.permInd, n);
                SETMARK(CellMarkers1, tv.markcell1)
                SETMARK(CellMarkers2, tv.markcell2)
                for (i=0; i<n; i+=Part->cls[i]) {
                    if (Part->cls[i] == 1) {
                        arg = NextCand->lab[i];
                        val = CheckAutList->lab[i];
                        SETPAIRSAUT(arg, val)
                        if (tv.preprocessed && Diff[arg])
                            MakeTree(arg, val, tv.input_graph, n, TRUE);
                    }
                    else {
                        k = i;
                        for (j=i; j<i+Part->cls[i]; j++) {
                            arg = arg1 = NextCand->lab[j];
                            if (CellMarkers1[arg] != tv.markcell1) {
                                CellMarkers1[arg] = tv.markcell1;
                                while ((CellMarkers2[CheckAutList->lab[k]] == tv.markcell2) && (k < i+Part->cls[i])) {
                                    k++;
                                }
                                if (k < i+Part->cls[i]) {
                                    val = val1 = CheckAutList->lab[k];
                                    CellMarkers2[val] = tv.markcell2;
                                    SETPAIRSAUT(arg, val)
                                    if (tv.preprocessed && Diff[arg])
                                        MakeTree(arg, val, tv.input_graph, n, TRUE);
                                    tmp = FirstNeighbour(arg, NextCand, Part, CellMarkers1, tv.markcell1, &arg, n);
                                    if (tmp) {
                                        CellMarkers1[arg] = tv.markcell1;
                                        tmp = FirstNeighbour(val, CheckAutList, Part, CellMarkers2, tv.markcell2, &val, n);
                                        CellMarkers2[val] = tv.markcell2;
                                        SETPAIRSAUT(arg, val)
                                        if (tv.preprocessed && Diff[arg])
                                            MakeTree(arg, val, tv.input_graph, n, TRUE);
                                        while (tmp) {
                                            tmp = NextNeighbour(arg, NextCand, Part, CellMarkers1, tv.markcell1, &arg, n);
                                            if (tmp) {
                                                CellMarkers1[arg] = tv.markcell1;
                                                tmp = NextNeighbour(val, CheckAutList, Part, CellMarkers2, tv.markcell2, &val, n);
                                                if (tmp) {
                                                    CellMarkers2[val] = tv.markcell2;
                                                    SETPAIRSAUT(arg, val)
                                                    if (tv.preprocessed && Diff[arg])
                                                        MakeTree(arg, val, tv.input_graph, n, TRUE);
                                                }
                                            }
                                        }
                                        arg = arg1;
                                        val = val1;
                                        do {
                                            tmp = NextNeighbour(arg, NextCand, Part, CellMarkers1, tv.markcell1, &arg, n);
                                            if (tmp) {
                                                CellMarkers1[arg] = tv.markcell1;
                                                tmp = NextNeighbour(val, CheckAutList, Part, CellMarkers2, tv.markcell2, &val, n);
                                                if (tmp) {
                                                    CellMarkers2[val] = tv.markcell2;
                                                    SETPAIRSAUT(arg, val)
                                                    if (tv.preprocessed && Diff[arg])
                                                        MakeTree(arg, val, tv.input_graph, n, TRUE);
                                                }
                                            }
                                        } while (tmp);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            
            if (isautom_swg_pair((graph*)tv.input_graph, AUTPERM, tv.options->digraph, m, n)) {
                if (!findperm(gensB, AUTPERM, n)) {
                    VERB_TIME_MINUS(2,tvc.schreier3);
                    addgenerator(&gpB, &gensB, AUTPERM, n);
                    VERB_TIME_PLUS(2,tvc.schreier3);
                    VERBOSITY(2) {
                        if (color) {
                            fprintf(outfile, "\033[0;31m[A(%d,%d)]\033[0m ", CheckAutList->level, CheckAutList->keptname);
                        } else {
                            fprintf(outfile, "[A(%d,%d)] ", CheckAutList->level, CheckAutList->keptname);
                        }
                    }
                    tv.stats->numgenerators++;
                    orbjoin_sp_perm(tv.orbits, AUTPERM, OrbList, n, &tv.stats->numorbits);
                    ti.thegrouphaschanged = TRUE;
                    ti.identitygroup = FALSE;
                    if (tv.options->writeautoms) {
                        VERBOSITY(2) fprintf(outfile, "\n");
                    }
                    if (tv.options->writeautoms) {
                        fprintf(outfile, "Gen(A) #%d: ", tv.stats->numgenerators);
                        writeperm(outfile, AUTPERM, tv.options->cartesian, tv.options->linelength, n);
                    }
                    if (tv.options->userautomproc) {
                        (*tv.options->userautomproc)(tv.stats->numgenerators, AUTPERM, n);
                    }
                }
                else {
                    VERBOSITY(2) {
                        if (color) {
                            fprintf(outfile, "\033[0;31m[A*(%d,%d)]\033[0m ", CheckAutList->level, CheckAutList->keptname);
                        } else {
                            fprintf(outfile, "[A*(%d,%d)] ", CheckAutList->level, CheckAutList->keptname);
                        }
                    }
                }
                
                // CONTROLLARE
                //                if (TempOrbits) {
                //                    if (tv.compstage == 0) {
                //                        for (j=0; j<tv.permInd; j++) {
                //                            orbjoin_sp_pair(TempOrbits, TempOrbList, n,
                //                                            PrmPairs[j].arg, PrmPairs[j].val, &numtemporbits);
                //                        }
                //                    }
                //                    else {
                //                        orbjoin(TempOrbits, AUTPERM, n);
                //                    }
                //                } else {
                orbjoin(tv.currorbit, AUTPERM, n);
                //                }
                if (tv.compstage == 1) {
                    CheckAutList->stnode->index++;
                    VERBOSITY(4) Print_Index(CheckAutList->stnode,7);
                }
                return TRUE;
            }
        }
        CheckAutList = CheckAutList->next_samecode;
    }
    return FALSE;
}

int CheckForMatching(Candidate *CurrCand, Candidate *NextCand, Partition *Part, int m, int n) {
    int i, j, vtx, vtx1, temp, tgt_level, numtemporbits, pos;
    TracesLevels *TempLevel;
    Candidate *CheckAutList;
    int *cls;
    searchtrie *TrieCandFrom, *TrieCheckFrom;
    boolean CodeVerify;
    int this_level;
    
    cls = Part->cls;
    numtemporbits = 0;
    tv.gotonode = NULL;
    VERB_PRINT("CFM",3,FALSE)
    
    this_level = NextLevel->level;
    CheckAutList = CodeArray[CLEANUP_CODES(NextCand->singcode)].sinFST;
    
    while (CheckAutList) {
        TempLevel = NextLevel;
        if (CheckAutList->do_it) {
            TrieCheckFrom = CheckAutList->stnode->father;
            TrieCandFrom = CurrCand->stnode;
            while (TrieCandFrom != TrieCheckFrom) {
                TrieCandFrom = TrieCandFrom->father;
                TrieCheckFrom = TrieCheckFrom->father;
                TempLevel = TempLevel->prev;
            }
            if (tv.permInd) ResetAutom(tv.permInd, n);
            
            CodeVerify = TRUE;
            SETMARK(Markers, tv.mark)
            for (i=TempLevel->singstart; i<NextLevel->singend; i++) {
                Markers[NextCand->lab[Singletons[i]]] = tv.mark;
            }
            for (i=TempLevel->singstart; i<NextLevel->singend; i++) {
                pos = Singletons[i];
                vtx1 = CheckAutList->lab[pos];
                if (Markers[vtx1] != tv.mark) {
                    CodeVerify = FALSE;
                    break;
                }
                vtx = NextCand->lab[pos];
                if (vtx != vtx1) {
                    SETPAIRSAUT(vtx, vtx1)
                }
                if (tv.preprocessed && Diff[vtx1]) {
                    MakeTree(vtx, vtx1, tv.input_graph, n, TRUE);
                }
            }
            if (CodeVerify) {
                if (isautom_swg_pair((graph*)tv.input_graph, AUTPERM, tv.options->digraph, m, n)) {
                    
                    if (!findperm(gensB, AUTPERM, n)) {
                        VERB_TIME_MINUS(2,tvc.schreier3);
                        if (tv.options->generators) addpermutation(&gensB, AUTPERM, n);
                        VERB_TIME_PLUS(2,tvc.schreier3);
                        
                        if (CheckAutList->stnode->father == CurrCand->stnode) {
                            if (TempOrbits) {
                                for (j=0; j<tv.permInd; j++) {
                                    orbjoin_sp_pair(TempOrbits, TempOrbList, n, PrmPairs[j].arg, PrmPairs[j].val, &numtemporbits);
                                }
                            } else {
                                orbjoin(tv.currorbit, AUTPERM, n);
                            }
                        }
                        
                        tv.stats->numgenerators++;
                        
                        for (j=0; j<tv.permInd; j++) {
                            orbjoin_sp_pair(tv.orbits, OrbList, n, PrmPairs[j].arg, PrmPairs[j].val, &tv.stats->numorbits);
                        }
                        
                        ti.thegrouphaschanged = TRUE;
                        ti.first_matching = TRUE;
                        VERBOSITY(2) {
                            if (color) {
                                fprintf(outfile, "\033[0;31m[M(%d)]\033[0m ", CheckAutList->keptname);
                            } else {
                                fprintf(outfile, "[M(%d)] ", CheckAutList->keptname);
                            }
                        }
                        if (tv.options->writeautoms) {
                            VERBOSITY(2) fprintf(outfile, "\n");
                        }
                        if (tv.options->writeautoms) {
                            fprintf(outfile, "Gen(M) #%d: ", tv.stats->numgenerators);
                            writeperm(outfile, AUTPERM, tv.options->cartesian, tv.options->linelength, n);
                        }
                        if (tv.options->userautomproc) {
                            (*tv.options->userautomproc)(tv.stats->numgenerators, AUTPERM, n);
                        }
                        
                    }
                    else {
                        VERBOSITY(2) {
                            if (color) {
                                fprintf(outfile, "\033[0;31m[M*]\033[0m");
                            } else {
                                fprintf(outfile, "[M*]");
                            }
                        }
                        if (TempOrbits) {
                            for (j=0; j<tv.permInd; j++) {
                                orbjoin_sp_pair(TempOrbits, TempOrbList, n,
                                                PrmPairs[j].arg, PrmPairs[j].val, &numtemporbits);
                            }
                        } else {
                            orbjoin(tv.currorbit, AUTPERM, n);
                        }
                    }
                    
                    TrieCandFrom = NULL;
                    TrieCheckFrom = CheckAutList->stnode;
                    if (CurrCand->stnode->level <= 1) {
                        tgt_level = CurrCand->stnode->level + 1;
                        while (TrieCheckFrom->level > tgt_level) {
                            TrieCheckFrom = TrieCheckFrom->father;
                        }
                    }
                    else {
                        if (this_level <= TrieCheckFrom->level) {
                            tgt_level = this_level;
                            while (TrieCheckFrom->level != tgt_level) {
                                TrieCheckFrom = TrieCheckFrom->father;
                            }
                        }
                        else {
                            TrieCandFrom = CurrCand->stnode;
                            tgt_level = TrieCheckFrom->level;
                            while (TrieCandFrom->level != tgt_level) {
                                TrieCandFrom = TrieCandFrom->father;
                            }
                        }
                    }
                    if (TrieCandFrom) {
                        while (TrieCandFrom->father != TrieCheckFrom->father) {
                            TrieCandFrom = TrieCandFrom->father;
                            TrieCheckFrom = TrieCheckFrom->father;
                        }
                    }
                    else {
                        if ((TrieCheckFrom->level > 1) && (TrieCheckFrom->father != CurrCand->stnode)) {
                            TrieCandFrom = CurrCand->stnode;
                            TrieCheckFrom = TrieCheckFrom->father;
                            while (TrieCandFrom->father != TrieCheckFrom->father) {
                                TrieCandFrom = TrieCandFrom->father;
                                TrieCheckFrom = TrieCheckFrom->father;
                            }
                        }
                    }
                    
                    while (TrieCheckFrom->goes_to) {
                        TrieCheckFrom = TrieCheckFrom->goes_to;
                    }
                    
                    TempLevel = RootLevel;
                    for (temp=1; temp<=this_level; temp++) {
                        TempLevel = TempLevel->next;
                        if (CheckAutList->lab[TempLevel->tgtpos] != NextCand->lab[TempLevel->tgtpos]) {
                            break;
                        }
                    }
                    
                    if (temp == this_level) {
                        if (TempOrbits) {
                            for (j=0; j<tv.permInd; j++) {
                                orbjoin_sp_pair(TempOrbits, TempOrbList, n,
                                                PrmPairs[j].arg, PrmPairs[j].val, &numtemporbits);
                            }
                            
                        } else {
                            orbjoin(tv.currorbit, AUTPERM, n);
                        }
                    }
                    
                    if (CheckAutList->lab[TempLevel->tgtpos] >= NextCand->lab[TempLevel->tgtpos]) {
                        CheckAutList->do_it = FALSE;
                        if (TrieCandFrom) {
                            TrieCandFrom->index += TrieCheckFrom->index;
                            tv.newindex = 0;
                            TrieCheckFrom->goes_to = TrieCandFrom;
                            VERBOSITY(4) Print_Index(TrieCandFrom,1);
                        }
                        else {
                            if (CurrCand->stnode->level > 1) {
                                tv.newgotonode = TrieCheckFrom;
                                tv.newindex = TrieCheckFrom->index;
                            }
                            else {
                                tv.newgotonode = NULL;
                                tv.newindex = 0;
                            }
                        }
                    }
                    else {
                        if (TrieCandFrom) {
                            TrieCheckFrom->index += TrieCandFrom->index;
                            TrieCandFrom->goes_to = TrieCheckFrom;
                            VERBOSITY(4) Print_Index(TrieCheckFrom,2);
                        }
                        else {
                            TrieCheckFrom->index++;
                            VERBOSITY(4) Print_Index(TrieCheckFrom,3);
                        }
                        NextCand->do_it = FALSE;
                    }
                    return temp;
                }
            }
        }
        CheckAutList = CheckAutList->next_samesingcode;
    }
    return FALSE;
}

void Complete(sparsegraph *sg_orig, Candidate *Cand, Partition *Part, int cell,
              double *grpsize1, int *grpsize2, permnode **ring, int n) {
    int i, k;
    int arg, val;
    
    VERB_PRINT("CMPL",3,FALSE)
    k = cell + Part->cls[cell];
    
    if (tv.permInd) ResetAutom(tv.permInd, n);
    for (i = cell; i < k; i++) {
        tv.currorbit[Cand->lab[i]] = Cand->lab[k];
        arg = Cand->lab[i];
        val = Cand->lab[i+1];
        VERB_PRINT("spt1",3,FALSE)
        SETPAIRSAUTANDTREE(arg, val)
    }
    arg = Cand->lab[i];
    val = Cand->lab[cell];
    VERB_PRINT("spt2",3,FALSE)
    SETPAIRSAUTANDTREE(arg, val)
    SPECIALGENERATORS
    
    if (Part->cls[cell] > 1) {
        if (tv.permInd) ResetAutom(tv.permInd, n);
        arg = Cand->lab[cell];
        val = Cand->lab[cell+1];
        VERB_PRINT("spt3",3,FALSE)
        SETPAIRSAUTANDTREE(arg, val)
        arg = Cand->lab[cell+1];
        val = Cand->lab[cell];
        VERB_PRINT("spt4",3,FALSE)
        SETPAIRSAUTANDTREE(arg, val)
        SPECIALGENERATORS
    }
    Factorials[NextLevel->level] = TRUE;
}

int CompStage(sparsegraph *g_arg, Partition *CurrPart, /* Current Partition */
              Partition *NextPart, /* Next Partition */
              Candidate *CurrCand, /* Current Candidate */
              Candidate *NextCand, /* Next Candidate */
              int m,
              int n) {
    
    int k, num_indv;
    int temp, search_vtx, indiv_vtx, expath_startcode;
    boolean closeloop, has_nexttcell;
    boolean own_orbit;
    Candidate *NL_liststart;
    searchtrie *TreeNode;
    
#ifdef NAUTY_IN_MAGMA
    if (main_seen_interrupt) return NAUTY_KILLED;
#else
    if (nauty_kill_request) return NAUTY_KILLED;
#endif
    
    VERBOSITY_IS(1) {
        fprintf(outfile,"-    %12d (-> %d)\r", CurrCand->name, CurrLevel->listend->name);
    }
    VERB_PRINT("CSNew",3,TRUE)
    
    VERBOSITY(4) {
        fprintf(outfile,"\033[0;35mFROM: ");
        Print_Candidate(CurrCand, CurrCand, CurrLevel->level, CurrPart->cells, NULL, n);
        fprintf(outfile,"(%d)\033[0m",CurrCand->stnode->index);
    }
    
    if (!TCellLevel || (NextLevel->level > TCellLevel->level)) {
        if (!(*TARGETCELL)(g_arg, CurrCand, CurrPart, n, m, CurrLevel)) {
            if (CurrLevel->level == 0) {
                Free_Level(CurrLevel->next);
                CurrLevel->next = NextLevel = NULL;
            }
            tv.finalnumcells = CurrPart->cells;
            return 0;
        }
    }
    tv.newgotonode = NULL;   // CONTROLLARE
    
    /*  CANDIDATE */
    TreeNode = CurrCand->stnode;
    while (TreeNode) {
        if (TreeNode->goes_to) {
            CurrCand->do_it = FALSE;
            break;
        }
        TreeNode = TreeNode->father;
    }
    
    if (CurrCand->do_it) {
        /* is the first fixed vertex in its own orbit? (or is this the first level of the tree?) */
        temp = CurrCand->lab[FirstLevel->tgtpos];
        own_orbit = ((tv.orbits[temp] == temp) || NextLevel->level == 1);
        
        if (own_orbit) {
            Schreier_Use(CurrCand, n);
            if (ti.minimalinorbits) {
                /* Copy Candidate */
                memcpy(NextCand->lab, CurrCand->lab, n*sizeof(int));
                memcpy(NextCand->invlab, CurrCand->invlab, n*sizeof(int));
                tvc.conta2++;
                
                if (!CurrCand->sortedlab) Sort_target_cell(CurrCand);
                
                for (k = NextLevel->tgtcell; k < NextLevel->tgtend; k++) {
                    NextCand->singcode = CurrCand->singcode;
                    NextCand->vertex = CurrCand->lab[k];
                    NextCand->level = NextLevel->level;
                    NextCand->name = ++tv.name;
                    if (NextCand->name == (NAUTY_INFINITY-2)) {
                        fprintf(ERRFILE, "Search tree too big!\n");
                        exit(1);
                    }
                    
                    search_vtx = tv.currorbit[NextCand->vertex];
                    
                    if (search_vtx != NextCand->vertex) {
                        VERBOSITY(4) Print_Skipped(NextCand);
                        Index_update(CurrCand, TreeNode, search_vtx);
                    }
                    else {
                        VERBOSITY(4) Print_Refine(NextCand);
                        CopyPart(NextPart, CurrLevel->part, n);
                        tvc.conta3++;
                        if (NextLevel->tgtsize == 2) {
                            num_indv = 2;
                            NextCand->singcode = MASHCOMM(NextCand->singcode, CurrCand->lab[NextLevel->tgtcell]);
                            NextCand->singcode = MASHCOMM(NextCand->singcode, CurrCand->lab[NextLevel->tgtcell+1]);
                            if (NextLevel->singstart == NextLevel->singend) {
                                Singletons[NextLevel->singend++] = NextLevel->tgtcell;
                                Singletons[NextLevel->singend++] = NextLevel->tgtcell+1;
                            }
                        }
                        else {
                            num_indv = 1;
                            NextCand->singcode = MASHCOMM(NextCand->singcode, NextCand->vertex);
                            if (NextLevel->singstart == NextLevel->singend) {
                                Singletons[NextLevel->singend++] = NextLevel->tgtpos;
                            }
                        }
                        
                        /* INDIVIDUALIZATION-REFINEMENT */
                        Individualize(NextPart, NextCand, NextCand->vertex, NextLevel->tgtcell, 0);
                        CStack[0] = NextLevel->tgtpos;
                        
                        tv.stats->numnodes++;
                        NextLevel->levelcounter++;
                        tv.answ = Traces_refine(NextCand,
                                                NextPart,
                                                n,
                                                NextLevel->tgtcell, /* int targetcell (n=notargetcell) */
                                                num_indv, /* int num_indv */
                                                CurrPart->code, /* int startcode */
                                                6,  /* int make_code */
                                                TRUE, /* boolean trc */
                                                FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                                                TRUE  /* boolean sng */
                                                );
                        
                        if (tv.augmented_cells == 0 && !tv.options->weighted) {
                            Complete(tv.input_graph, NextCand, NextPart, NextLevel->tgtcell,
                                     &(tv.stats->grpsize1), &(tv.stats->grpsize2), &gensB, n);
                            if (NextLevel->tgtsize > 2) {
                                MakeDiscrete(NextPart, NextLevel->tgtcell);
                            }
                        }
                        
                        /* END INDIVIDUALIZATION-REFINEMENT */
                        
                        VERBOSITY(4) {
                            fprintf(outfile,"ANSW: %d (vtx: %d, cells: %d (/%d), code: %d)\n",tv.answ, NextCand->vertex+labelorg, NextPart->cells, tv.finalnumcells, NextCand->code);
                        }
                        
                        switch (tv.answ) {
                            case 0:                /* Interrupted refinement: do not add to the list */
                                tv.stats->interrupted++;
                                break;
                                
                            case 1 :    /* The same trace has been found once more : add to the list */
                                NextCand->keptname = ++tv.keptname;
                                VERBOSITY(2) Print_Candidate(NextCand, CurrCand, NextLevel->level, NextPart->cells, NULL,n);
                                
                                NextCand->do_it = TRUE;
                                
                                if (ti.use_checkmatching) {
                                    closeloop = CheckForMatching(CurrCand, NextCand, NextPart, m, n);
                                }
                                
                                if (NextCand->do_it) {
                                    /* EXPERIMENTAL PATH */
                                    expath_startcode = NextPart->code;
                                    
                                    if (NextLevel->next) {
                                        tv.indiv_count = 1;
                                        ExpathLevel = NextLevel->next;
                                        VERB_TIME_MINUS(2,tvc.expaths);
                                        indiv_vtx = ExperimentalStep(NextPart, NextCand, m, n, expath_startcode, 4);
                                        VERB_TIME_PLUS(2,tvc.expaths);
                                    }
                                    if (NextLevel->level+tv.indiv_count < NextLevel->first_expath_lgh) {
                                        NextLevel->short_expath_lgh = NextLevel->level+tv.indiv_count;
                                    }
                                }
                                else {
                                    if (closeloop < NextLevel->level) k = NextLevel->tgtend;
                                }
                                
                                if (!tv.options->getcanon &&
                                    NextLevel != ExpathLevel &&
                                    (IndivLevel->level == NextLevel->level) &&
                                    (CurrLevel->keptcounter > 3) &&
                                    (NextPart->cells == n)) {
                                    
                                    VERBOSITY(2) fprintf(outfile, "\n");
                                    tv.finalnumcells = n;
                                    ExitFromCompstage(CurrCand, NextCand, n, 0);
                                    return 0;
                                }
                                
                                /* ANY AUTOMORPHISM? */
                                VERB_TIME_MINUS(2,tvc.autchk);
                                tv.newindex = 0;
                                if (NextCand->do_it && (NextPart->cells >= tv.finalnumcells)) {
                                    closeloop = CheckForAutomorphisms(CurrCand, NextCand, m, n, NextPart);
                                    if (!NextCand->do_it && closeloop < NextLevel->level) k = NextLevel->tgtend;
                                }
                                VERB_TIME_PLUS(2,tvc.autchk);
                                
                                if (NextCand->do_it) {
                                    Add_to_nextlevel (NextCand, n);
                                    NextLevel->keptcounter++;
                                    NextLevel->listend->stnode = searchtrie_make(NextCand->name, NextCand->vertex, NextLevel->listend->level, CurrCand->stnode, n);
                                }
                                VERBOSITY(2) fprintf(outfile, "\n");
                                break;
                                
                            case 2 :    /* Delete the old list and start a new one: a better trace has been found */
                                if (NextPart->cells == n) {
                                    tv.stats->canupdates++;
                                    if (tv.options->usercanonproc != NULL) {
                                        (*tv.options->usercanonproc)((graph*)tv.input_graph, NextCand->lab, (graph*)tv.cangraph, tv.stats->canupdates, NextCand->code, m, n);
                                    }
                                }
                                NextLevel->indvtx = NextCand->vertex;
                                has_nexttcell = FALSE;
                                
                                /* First Candidate at current level */
                                if ((NextLevel->level > 1) && !NextLevel->liststart && tv.augmented_cells) {
                                    VERBOSITY(1) Print_Level(*CurrLevel, CurrLevel->level, n);
                                    VERB_PRINT("FirstCand ",3,FALSE)
                                    
                                    tv.stats->treedepth = CurrLevel->level;
                                    LEVEL_STATS_INIT;
                                    
                                    NextLevel->liststart = NewCandidate(n, &GarbList, TRUE);
                                    NextLevel->listend = NL_liststart = NextLevel->liststart;
                                    NL_liststart->level = NextLevel->level;
                                    
                                    CopyCand(NL_liststart, NextCand, n, NULL, NULL);
                                    CopyPart(NextLevel->part, NextPart, n);
                                    NL_liststart->keptname = ++tv.keptname;
                                    
                                    VERBOSITY(2) Print_Candidate(NL_liststart, CurrCand,NextLevel->level, NextLevel->part->cells, NULL,n);
                                    
                                    /* EXPERIMENTAL PATH */
                                    NextLevel->first_expath_lgh = NextLevel->short_expath_lgh = CurrLevel->short_expath_lgh;
                                    if (NextLevel->next) {
                                        tv.indiv_count = 1;
                                        expath_startcode = NextPart->code;
                                        ExpathLevel = NextLevel->next;
                                        VERB_TIME_MINUS(2,tvc.expaths);
                                        indiv_vtx = ExperimentalStep(NextPart, NL_liststart, m, n, expath_startcode, 3);
                                        VERB_TIME_PLUS(2,tvc.expaths);
                                    }
                                    
                                    VERBOSITY(2) fprintf(outfile,"\n");
                                    
                                    tv.newindex = 0;
                                    NextLevel->listend->stnode = searchtrie_make(NextCand->name, NextCand->vertex, NextLevel->listend->level, CurrCand->stnode, n);
                                    
                                    //                                    CONTROLLARE
                                    //                                    if (tv.brkstpcount) {
                                    //                                        AuxLevel = NextLevel;
                                    //                                        while (AuxLevel->next && !BreakSteps[AuxLevel->level]) {
                                    //                                            AuxLevel = AuxLevel->next;
                                    //                                        }
                                    //                                        if (AuxLevel) NL_liststart->firstsingcode = AuxLevel->singcode;
                                    //                                    }
                                    
                                    AddCodes_to_nextlevel (NL_liststart);
                                    
                                    if (!tv.options->getcanon &&
                                        NextLevel != ExpathLevel &&
                                        (IndivLevel->level == NextLevel->level) &&
                                        (CurrLevel->keptcounter > 3) &&
                                        (NextPart->cells == n)) {
                                        tv.finalnumcells = n;
                                        ExitFromCompstage(CurrCand, NextCand, n, 1);
                                        return 0;
                                    }
                                }
                                else {
                                    /* New Candidate at current level */
                                    if (tv.augmented_cells) {
                                        VERBOSITY(2) {
                                            if (NextLevel->liststart) Print_Line(tv.linelgth, "-", TRUE);
                                        }
                                        RemoveFromLevel(NextLevel->level);
                                        LEVEL_STATS_UPDATE
                                    } else {
                                        if (CurrLevel->level) {
                                            VERBOSITY(1) Print_Level(*CurrLevel, CurrLevel->level, n);
                                        }
                                        tv.stats->treedepth = CurrLevel->level;
                                        LEVEL_STATS_INIT;
                                    }
                                    
                                    NextLevel->liststart = NewCandidate(n, &GarbList, TRUE);
                                    NextLevel->listend = NL_liststart = NextLevel->liststart;
                                    
                                    CopyCand(NL_liststart, NextCand, n, NULL, NULL);
                                    CopyPart(NextLevel->part, NextPart, n);
                                    
                                    has_nexttcell = (*TARGETCELL)(g_arg, NextCand, NextPart, n, m, NextLevel);
                                    
                                    if (!has_nexttcell) {
                                        tv.stats->canupdates++;
                                        if (tv.options->usercanonproc != NULL) {
                                            (*tv.options->usercanonproc)((graph*)tv.input_graph, NextCand->lab, (graph*)tv.cangraph, tv.stats->canupdates, NextCand->code, m, n);
                                        }
                                    }
                                    
                                    /* First expath */
                                    VERB_PRINT("FirstExpath\n",3,FALSE)
                                    tv.newindex = 0;
                                    NextLevel->listend->stnode = searchtrie_make(NextCand->name, NextCand->vertex, NextLevel->listend->level, CurrCand->stnode, n);
                                    
                                    memset(BreakSteps, 0, n*sizeof(int));
                                    tv.brkstpcount = 0;
                                    
                                    /* EXPERIMENTAL PATH */
                                    tv.indiv_count = 0;
                                    tv.finalnumcells = n;
                                    expath_startcode = NextPart->code;
                                    ExpathLevel = NextLevel;
                                    
                                    VERB_TIME_MINUS(2,tvc.expaths);
                                    while (has_nexttcell) {
                                        tv.indiv_count++;
                                        ExpathLevel = ExpathLevel->next;
                                        indiv_vtx = ExperimentalStep(NextPart, NL_liststart, m, n, 0, 2);
                                        ExpathLevel->indvtx = indiv_vtx;
                                        has_nexttcell = (*TARGETCELL)(g_arg, NL_liststart, NextPart, n, m, ExpathLevel);
                                    }
                                    VERB_TIME_PLUS(2,tvc.expaths);
                                    
                                    NextLevel->first_expath_lgh = NextLevel->short_expath_lgh = minint(CurrLevel->short_expath_lgh, NextLevel->level+tv.indiv_count);
                                    
                                    if (ExpathLevel->next) {
                                        Free_Level(ExpathLevel->next);
                                    }
                                    ExpathLevel->next = NULL;
                                    if (NextPart->cells < n) {
                                        tv.finalnumcells = minint(NextPart->cells,tv.finalnumcells);
                                    }
                                    
                                    NextLevel->liststart->level = NextLevel->level;
                                    
                                    /* Second expath */
                                    VERB_PRINT("SecondExpath",3,FALSE)
                                    /* EXPERIMENTAL PATH */
                                    CopyPart(NextPart, NextLevel->part, n);
                                    NL_liststart->keptname = ++tv.keptname;
                                    VERBOSITY(2) Print_Candidate(NL_liststart, CurrCand,NextLevel->level, NextLevel->part->cells, &NextPart->code,n);
                                    if (NextLevel->next) {
                                        tv.indiv_count = 1;
                                        ExpathLevel = NextLevel->next;
                                        VERB_TIME_MINUS(2,tvc.expaths);
                                        indiv_vtx = ExperimentalStep(NextPart, NL_liststart, m, n, expath_startcode, 5);
                                        VERB_TIME_PLUS(2,tvc.expaths);
                                    }
                                    VERBOSITY(2) fprintf(outfile,"\n");
                                    
                                    AddCodes_to_nextlevel (NL_liststart);
                                    
                                    if (!tv.options->getcanon &&
                                        NextLevel != ExpathLevel &&
                                        (IndivLevel->level == NextLevel->level) &&
                                        (CurrLevel->keptcounter > 3) &&
                                        (NextPart->cells == n)) {
                                        tv.finalnumcells = n;
                                        ExitFromCompstage(CurrCand, NextCand, n, 2);
                                        return 0;
                                    }
                                    tvc.conta5++;  // CONTROLLARE
                                }
                                break;
                            default:
                                break;
                        }
                    }
                } /* end for */
            }
        }
    }
    
    /* REMOVE CURRENT CANDIDATE */
    CurrLevel->liststart = CurrCand->next;
    if (CurrCand->next == NULL) {
        CurrLevel->listend = NULL;
    }
    CurrLevel->listcounter--;
    CurrCand->next = GarbList;
    GarbList = CurrCand;
    return 0;
}

int CompStage1(sparsegraph *g_arg, Partition *CurrPart, Partition *NextPart,
               Candidate *CurrCand, Candidate *NextCand,
               int m, int n) {
    int k;
    int search_vtx, indiv_vtx, next_indiv_vtx;
    boolean is_auto;
    searchtrie *TreeNode;
    TracesLevels *NNLev, *AuxLevel;
    
#ifdef NAUTY_IN_MAGMA
    if (main_seen_interrupt) return NAUTY_KILLED;
#else
    if (nauty_kill_request) return NAUTY_KILLED;
#endif
    
    VERBOSITY(2) {
        Print_Line(32, "=", TRUE);
    }
    VERB_PRINT("CS1\n",3,TRUE)
    
    memset(RefCells, 0, n*sizeof(int));
    memset(MultRefCells, 0, n*sizeof(int));
    
    ti.thegrouphaschanged = TRUE;
    FixBase(fix, NextCand, 0, NextLevel->level);
    if (!ti.identitygroup) {
        VERB_TIME_MINUS(2,tvc.schreier2);
        tv.currorbit = getorbits(fix, tv.nfix, gpB, &gensB, n);
        VERB_TIME_PLUS(2,tvc.schreier2);
    }
    else {
        memcpy(tv.currorbit, IDENTITY_PERM, n*sizeof(int));
    }
    
    if (NextLevel->next) {
        UpdateLabInv(NextCand, NextLevel->next->tgtcell, NextLevel->next->tgtsize);
    }
    memcpy(CurrCand->lab,NextCand->lab,n*sizeof(int));
    memcpy(CurrCand->invlab,NextCand->invlab,n*sizeof(int));
    
    tv.cctcell = CurrCand->lab;   // verificare tv.cctcell
    //    fprintf(outfile, "Trie_newA\n");
    trieroot = trie_new(n);
    trieref = trieroot;
    indiv_vtx = NextCand->vertex;
    NNLev = NextLevel->next;
    
    do {
        next_indiv_vtx = CurrCand->lab[NNLev->tgtcell+NNLev->index];
        if (tv.currorbit[next_indiv_vtx] != next_indiv_vtx) {
            search_vtx = tv.currorbit[next_indiv_vtx];
            TreeNode = AutRoot;
            if (TreeNode && TreeNode->first_child) {
                TreeNode = TreeNode->first_child;
                while (TreeNode) {
                    if (TreeNode->vtx == search_vtx) {
                        break;
                    }
                    TreeNode = TreeNode->next_sibling;
                }
                if (TreeNode) {
                    while (TreeNode->goes_to) {
                        TreeNode = TreeNode->goes_to;
                    }
                    TreeNode->index++;
                }
            }
        } else {
            CopyCand(NextCand, CurrCand, n, NULL, NULL);
            CopyPart(NextPart, CurrPart, n);
            NextCand->name = ++tv.name;
            NextCand->keptname = ++tv.keptname;
            NextCand->level = NextLevel->level;
            NextCand->code = NextPart->code;
            if (NextCand->name == (NAUTY_INFINITY-2)) {
                NextCand->name = tv.name = 1;
            }
            
            Individualize(NextPart, NextCand, indiv_vtx, NextLevel->tgtcell, 0);
            
            VERBOSITY(2) {
                Print_Candidate(NextCand, CurrCand, NextLevel->level, NextPart->cells, NULL, n);
            }
            ExpathLevel = NextLevel->next;
            trieref = trieroot;
            
            tv.stats->numnodes++;
            NextLevel->levelcounter++;
            Traces_refine(NextCand,
                          NextPart,
                          n,
                          NextLevel->tgtcell, /* int targetcell (n=notargetcell) */
                          1, /* int num_indv */
                          CurrPart->code, /* int startcode */
                          5,  /* int make_code */
                          FALSE, /* boolean trc */
                          3, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                          FALSE  /* boolean sng */
                          );
            RefCells[CurrCand->lab[NNLev->tgtcell+NNLev->index] % n] = NextPart->cells;
            NextCand->level += tv.indiv_count;
            
            if ((NextPart->cells == tv.finalnumcells) || (NextPart->cells == n)) {
                /* ANY AUTOMORPHISM? */
                VERB_TIME_MINUS(2,tvc.autchk);
                is_auto = CheckForAutomorphisms2(NextCand, m, n, NextPart);
                VERB_TIME_PLUS(2,tvc.autchk);
                
                if (!is_auto) {
                    /* ADD TO NEXT LEVEL */
                    Add_to_nextlevel(NextCand, n);
                    NextLevel->listend->stnode = searchtrie_make(NextCand->name, NextCand->lab[NextLevel->next->tgtpos], NextCand->level, AutRoot, n);
                    //                    tv.newgotonode = tv.gotonode = NULL;  CONTROLLARE
                }
            }
            VERBOSITY(2) {
                fprintf(outfile,"\n");
            }
        }
        
        (NNLev->index)++;
        if (NNLev->index == NNLev->tgtsize) {
            break;
        }
    } while (TRUE);
    
    for (k = 0; k < n; k++) {
        MultRefCells[RefCells[tv.currorbit[CurrCand->lab[k]]] % n]++;
    }
    VERBOSITY(2) {
        Print_Level(*(NextLevel), NextLevel->level, n);
        Print_Line(16+tv.digits+1, "=", FALSE);
        Print_Line(6, " ", FALSE);
        if (MultRefCells[0]) {
            fprintf(outfile, "%d", n);
            fprintf(outfile, " cells: %d; ", MultRefCells[0]);
        }
        for (k=1; k<n; k++) {
            if (MultRefCells[k]) {
                fprintf(outfile, "%d", k);
                fprintf(outfile, " cells: %d; ", MultRefCells[k]);
            }
        }
        Print_Line(6, " ", FALSE);
        Print_Line(20, "=", FALSE);
        fprintf(outfile," cpu time = %.6f seconds\n",(clock()-start_time) / CLOCKS_PER_SEC);
    }
    
    tv.compstage = 2;
#if !MAXN
    DYNALLOC1(RefCandInfo, RefCand, RefCand_sz, AutRoot->level+1, "Traces-CS1");
#endif
    
    TreeNode = AutRoot->first_child;
    RefCand[AutRoot->level].vtx = TreeNode->vtx;
    RefCand[AutRoot->level].index = TreeNode->index;
    RefCand[AutRoot->level].node = TreeNode;
    TreeNode = AutRoot;
    AuxLevel = NextLevel;
    
    VERB_TIME_MINUS(2,tvc.schreier2);
    getorbits(fix, tv.nfix, gpB, &gensB, n); // QUESTO VA CAMBIATO FARLO SOLO SE NECESSARIO O SPOSTARLO SU COMPSTAGE2
    VERB_TIME_PLUS(2,tvc.schreier2);
    
    
    while (TreeNode->level) {
        RefCand[TreeNode->level-1].pos = AuxLevel->tgtpos;
        AuxLevel = AuxLevel->prev;
        RefCand[TreeNode->level-1].node = TreeNode;
        RefCand[TreeNode->level-1].vtx = TreeNode->vtx;
        RefCand[TreeNode->level-1].index = NAUTY_INFINITY;
        if (TreeNode->level == CurrLevel->level) {
            RefCand[TreeNode->level-1].orbs = malloc(n*sizeof(int));
            if (RefCand[TreeNode->level-1].orbs == NULL) {
                fprintf(ERRFILE, "\nError, memory not allocated.\n");
                exit(1);
            }
            memcpy(RefCand[TreeNode->level-1].orbs, findcurrorbits(gpB,TreeNode->level-1), n*sizeof(int));
        } else {
            RefCand[TreeNode->level-1].orbs = NULL;
        }
        TreeNode = TreeNode->father;
    }
    tv.ref_order = NextLevel->level;
    NNLev->levelcounter = NNLev->keptcounter = 0;
    
    return 0;
}

int CompStage2(sparsegraph *g_arg, Partition *CurrPart, Partition *NextPart,
               Candidate *CurrCand, Candidate *NextCand,
               int m, int n) {
    int i, j, ref_kind;
    int gom_level, prfx, prefix_lgth;
    int indiv_vtx, fst_indiv_vtx, prf_nxt_indiv_vtx;
    boolean is_auto, bigger_orbit, adjust;
    searchtrie *TreeNode;
    TracesLevels *NNLev, *prefix_lev;
    int *comp_orbits;
    RefCandInfo RCPL;
    
#ifdef NAUTY_IN_MAGMA
    if (main_seen_interrupt) return NAUTY_KILLED;
#else
    if (nauty_kill_request) return NAUTY_KILLED;
#endif
    
    VERB_PRINT("CS2\n",3,TRUE)
//    Print_Candidate(CurrCand, CurrCand, CurrLevel->level, CurrPart->cells, NULL, n);
    fst_indiv_vtx = CurrCand->lab[FirstLevel->tgtpos];
    
    /* Is the first individualized vertex of this candidate in its orbit? */
    if ((tv.orbits[fst_indiv_vtx] == fst_indiv_vtx) || (fst_indiv_vtx == RefCand[0].vtx)) {
        NNLev = NextLevel->next;
        
        /* Are the individualized vertices of CurrCand a prefix of the current base? */
        prefix_lev = Prefix_Fix(CurrCand,fix,CurrLevel->level);
        if (prefix_lev->level == CurrLevel->level) {
            prefix_lev = prefix_lev->prev;
        }
        
        if (prefix_lev) {
            comp_orbits = findcurrorbits(gpB, prefix_lev->level);
            prf_nxt_indiv_vtx = CurrCand->lab[prefix_lev->next->tgtpos];
        } else {
            comp_orbits = tv.orbits;
            prf_nxt_indiv_vtx = CurrCand->lab[FirstLevel->tgtpos];
        }
        
        if ((comp_orbits[prf_nxt_indiv_vtx] == prf_nxt_indiv_vtx) || (fst_indiv_vtx == RefCand[0].vtx)) {
            FixBase(fix, CurrCand, 0, CurrLevel->level);
            
            VERB_TIME_MINUS(2,tvc.schreier1);
            gom_level = getorbitsmin(fix, tv.nfix, gpB, &gensB, &tv.currorbit,
                                     CurrCand->lab+NextLevel->tgtcell, NextLevel->tgtsize, n, TRUE);
            VERB_TIME_PLUS(2,tvc.schreier1);
            ti.thegrouphaschanged = FALSE;
            if (gom_level < tv.nfix) {
                adjust = Adjust_not_minimal_in_orbits(CurrCand, gom_level, n);
            }
            if ((gom_level == tv.nfix) || !adjust || (Prefix_Cand(CurrCand,CurrLevel->level) == CurrLevel->level)) { // l'ultima condizione può generalizzarsi?
                tv.currorbit = findcurrorbits(gpB, tv.nfix);
                bigger_orbit = FALSE;
                for (i=0; i<tv.nfix; i++) {
                    if (RefCand[i].index < FindOrbitSize(findcurrorbits(gpB, i), CurrCand->lab[RefCand[i].pos], n)) {
                        bigger_orbit = TRUE;
                        break;
                    }
                }
                if (!bigger_orbit) {
                    prefix_lgth = Prefix_Cand(CurrCand,CurrLevel->level);
                    for (i=0; i<NextLevel->tgtsize; i++) {
                        indiv_vtx = CurrCand->lab[NextLevel->tgtcell+i];
                        
                        if (!ti.cand_found) {
                            ti.cand_found = ((prefix_lgth == CurrLevel->level) && (indiv_vtx == RefCand[CurrLevel->level].vtx));
                            if (ti.cand_found) {
                                continue;
                            }
                        } else {
                            if (prefix_lgth+1 < tv.ref_order) {
                                
                                for (j=prefix_lgth+1; j<tv.ref_order; j++) {
                                    RefCand[j].index = RefCand[j].node->index;
                                }
                                if (prefix_lgth) {
                                    tv.ref_order = prefix_lgth+1;
                                } else {
                                    tv.ref_order = 0;
                                }
                            }
                        }
                        memset(CurrRefCells, 0, n*sizeof(int));
                        NNLev->index = 0;
                        ref_kind = 3;
                        
                        if ((tv.currorbit[indiv_vtx] == indiv_vtx) && (FindOrbitSize(tv.currorbit, indiv_vtx, n) <= RefCand[CurrLevel->level].index)) {
                            SETMARK(AutMarkers,tv.autmark);
                            do {
                                CopyCand(NextCand, CurrCand, n, NULL, NULL);
                                CopyPart(NextPart, CurrPart, n);
                                NextCand->name = ++tv.name;
                                NextCand->keptname = ++tv.keptname;
                                NextCand->level = NextLevel->level;
                                NextCand->code = NextPart->code;
                                tv.cctcell = NextCand->lab;
                                if (NextCand->name == (NAUTY_INFINITY-2)) {
                                    NextCand->name = tv.name = 1;
                                }
                                Individualize(NextPart, NextCand, indiv_vtx, NextLevel->tgtcell, 0);
                                VERBOSITY(2) {
                                    Print_Candidate(NextCand, CurrCand, NextLevel->level, NextPart->cells, NULL, n);
                                }
                                ExpathLevel = NextLevel->next;
                                trieref = trieroot;
                                
                                tv.stats->numnodes++;
                                NextLevel->next->levelcounter++;
                                tv.answ = Traces_refine(NextCand,
                                                        NextPart,
                                                        n,
                                                        NextLevel->tgtcell, /* int targetcell (n=notargetcell) */
                                                        1, /* int num_indv */
                                                        CurrPart->code, /* int startcode */
                                                        5,  /* int make_code */
                                                        FALSE, /* boolean trc */
                                                        ref_kind, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                                                        FALSE  /* boolean sng */
                                                        );
                                
                                if (!tv.answ) {
                                    NextLevel->next->keptcounter++;
                                    VERBOSITY(2) {
                                        fprintf(outfile,"\n");
                                    }
                                    break;
                                } else {
                                    if ((NextPart->cells == tv.finalnumcells) || (NextPart->cells == n)) {
                                        /* ANY AUTOMORPHISM? */
                                        VERB_TIME_MINUS(2,tvc.autchk);
                                        is_auto = CheckForAutomorphisms2(NextCand, m, n, NextPart);
                                        VERB_TIME_PLUS(2,tvc.autchk);
                                        if (is_auto) {
                                            VERBOSITY(2) {
                                                fprintf(outfile,"\n");
                                            }
                                            RCPL = RefCand[prefix_lgth];
                                            if (prefix_lgth == CurrLevel->level) {
                                                RCPL.node->index = FindOrbitSize(tv.currorbit, RefCand[CurrLevel->level].vtx, n);
                                            } else {
                                                TreeNode = Find_Node(RCPL.node->father,NextCand->lab[RCPL.pos]);
                                                if (!TreeNode->goes_to) {
                                                    RCPL.node->index += TreeNode->index;
                                                }
                                                TreeNode->goes_to = RCPL.node;
                                            }
                                            break;
                                        }
                                    }
                                    else {
                                        if (ref_kind == 3) {
                                            FixBase(fix, NextCand, 0, NextLevel->level);
                                            VERB_TIME_MINUS(2,tvc.schreier2);
                                            tv.NextLev_orbit = getorbits(fix, tv.nfix, gpB, &gensB, n);
                                            VERB_TIME_PLUS(2,tvc.schreier2);
                                            ref_kind = 4;
                                            SetOrbitSizes(CurrOrbSize,tv.NextLev_orbit,n);
                                            
                                            CurrRefCells[NextPart->cells % n] += CurrOrbSize[tv.NextLev_orbit[NextCand->lab[NextLevel->next->tgtpos]]];
                                            AutMarkers[tv.NextLev_orbit[NextCand->lab[NextLevel->next->tgtpos]]] = tv.autmark;
                                        } else {
                                            CurrRefCells[NextPart->cells % n] += CurrOrbSize[tv.NextLev_orbit[NextCand->lab[NextLevel->next->tgtpos]]];
                                        }
                                        
                                        if (CurrRefCells[NextPart->cells % n] > MultRefCells[NextPart->cells % n]) {
                                            VERBOSITY(2) {
                                                fprintf(outfile,"\n");
                                            }
                                            break;
                                        }
                                    }
                                }
                                VERBOSITY(2) {
                                    fprintf(outfile,"\n");
                                }
                                (NNLev->index)++;
                                if (NNLev->index == NNLev->tgtsize) {
                                    break;
                                }
                            } while (TRUE);
                        }
                        else {
                            if (prefix_lgth == CurrLevel->level) {
                                RefCand[prefix_lgth].node->index = FindOrbitSize(tv.currorbit, RefCand[CurrLevel->level].vtx, n);
                            }
                        }
                    }
                }
            }
        }
        else {
            prfx = Prefix_Cand(CurrCand,prefix_lev->next->level);
            if (comp_orbits[prf_nxt_indiv_vtx] == RefCand[prfx].vtx) {
                RefCand[prfx].node->index += CurrCand->stnode->index;
            }
        }
        
    }
    
    CurrLevel->liststart = CurrCand->next;
    if (CurrCand->next == NULL) {
        CurrLevel->listend = NULL;
    }
    CurrLevel->listcounter--;
    CurrCand->next = GarbList;
    GarbList = CurrCand;
    
    return 0;
}

void CopyCand(Candidate *W, Candidate *V,int n, int *lab, int *invlab) {
    
    tvc.conta0++;
    if (lab) {
        memcpy(W->lab, lab, n*sizeof(int));
        memcpy(W->invlab, invlab, n*sizeof(int));
    }
    else {
        memcpy(W->lab, V->lab, n*sizeof(int));
        memcpy(W->invlab, V->invlab, n*sizeof(int));
    }
    W->name = V->name;
    W->keptname = V->keptname;
    W->level = V->level;
    W->vertex = V->vertex;
    W->code = V->code;
    W->refcode = V->refcode;
    W->singcode = V->singcode;
    W->do_it = V->do_it;
    W->sortedlab = FALSE;
    W->stnode = NULL;
}

void CopyPart(Partition *P, Partition *Q, int n) {
    memcpy(P->cls, Q->cls, n*sizeof(int));
    memcpy(P->inv, Q->inv, n*sizeof(int));
    P->cells = Q->cells;
    P->code = Q->code;
    P->refcode = Q->refcode;
}

void copy_sg_structure(sparsegraph *sg2, sparsegraph *sg1) {
    int *d1, *e1, *w1;
    int n;
    size_t *v1;
    
    if (!sg2)
    {
        if ((sg2 = (sparsegraph*)ALLOCS(1, sizeof(sparsegraph))) == NULL)
        {
            fprintf(ERRFILE, "copy_sg: malloc failed\n");
            exit(1);
        }
        if (tv.options->weighted) SWG_INIT(*sg2);
        else SG_INIT(*sg2);
    }
    
    if (tv.options->weighted) SWG_VDE(sg1, v1, d1, e1, w1);
    else SG_VDE(sg1, v1, d1, e1);
    
    n = sg1->nv;
    if (tv.options->weighted) SWG_ALLOC(*sg2, n, sg1->elen, "copy_sg malloc");
    else SG_ALLOC(*sg2, n, sg1->elen, "copy_sg malloc");
    sg2->nv = n;
    sg2->nde = sg1->nde;
    sg2->elen = sg1->elen;
    if (tv.options->weighted) sg2->wlen = sg1->elen;
}

void Edge_Delete(int vertex, int sons, Candidate *Cand) {
    int d_vtx, j1, temp;
    int *sge, *sgw;
    
    if (TheGraph[vertex].d <= 1) {
        return;
    }
    
    d_vtx = TheGraph[vertex].d = TheGraph[vertex].d - sons;
    sge = TheGraph[vertex].e;
    sgw = TheGraph[vertex].w;
    
    for (j1=0; j1<d_vtx; j1++) {
        if (TheGraph[sge[j1]].one) {
            while (TheGraph[sge[TheGraph[vertex].d]].d == -1) {
                (TheGraph[vertex].d)++;
            }
            temp = sge[j1];
            sge[j1] = sge[TheGraph[vertex].d];
            sge[TheGraph[vertex].d] = temp;
            if (sgw) {
                temp = sgw[j1];
                sgw[j1] = sgw[TheGraph[vertex].d];
                sgw[TheGraph[vertex].d] = temp;
            }
        }
    }
    TheGraph[vertex].d = d_vtx;
}

int ExperimentalStep(Partition *NextPart, Candidate *NextCand, int m, int n, int startcode, int which_kind) {
    
    int i, iend, min, tmp, tcell, csize, indiv_vtx;
    
    VERB_PRINT("ES",3,FALSE)
    
    tcell = NextPart->inv[ExpathLevel->tgtcell];
    csize = NextPart->cls[tcell];
    
    /* EXPERIMENTAL PATH INDIVIDUALIZATION AND REFINEMENT */
    if (which_kind == 2) {
        min = NextCand->lab[tcell];
        tmp = tcell;
        iend = tcell + csize;
        for (i=tcell + 1; i<iend ; i++) {
            if (NextCand->lab[i] < min) {
                min = NextCand->lab[i];
                tmp = i;
            }
        }
    }
    else {
        tmp = tcell+KRAN(csize);
    }
    if ((which_kind == 3) || (which_kind == 5)) {
        indiv_vtx = ExpathLevel->indvtx;
    } else {
        indiv_vtx = NextCand->lab[tmp];
    }
    
    Individualize(NextPart, NextCand, indiv_vtx, tcell, which_kind);
    
    switch (which_kind) {
        case 2:
            Traces_refine(NextCand,
                          NextPart,
                          n,
                          tcell, /* int targetcell (n=notargetcell) */
                          1, /* int num_indv */
                          startcode, /* int startcode */
                          2,  /* int make_code */
                          FALSE, /* boolean trc */
                          FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                          FALSE  /* boolean sng */
                          );
            break;
        case 4:
            Traces_refine(NextCand,
                          NextPart,
                          n,
                          tcell, /* int targetcell (n=notargetcell) */
                          1, /* int num_indv */
                          startcode, /* int startcode */
                          4,  /* int make_code */
                          FALSE, /* boolean trc */
                          1, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                          FALSE  /* boolean sng */
                          );
            break;
        default:
            Traces_refine(NextCand,
                          NextPart,
                          n,
                          tcell, /* int targetcell (n=notargetcell) */
                          1, /* int num_indv */
                          startcode, /* int startcode */
                          which_kind,  /* int make_code */
                          FALSE, /* boolean trc */
                          2, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                          FALSE  /* boolean sng */
                          );
            break;
    }
    
    return indiv_vtx;
}

void factorial(double *size1, int *size2, int k) {
    int i;
    
    for(i = k; i; i--) {
        MULTIPLY(*size1, *size2, i);
    }
}

void factorial2(double *size1, int *size2, int k) {
    int i;
    
    for(i = k; i > 0; i -= 2) {
        MULTIPLY(*size1, *size2, i);
    }
}

boolean findperm(permnode *pn, int *p, int n) {
    permnode *rn;
    
    if (!pn) {
        return FALSE;
    }
    rn = pn;
    do {
        if (!memcmp(rn->p, p, n*sizeof(int))) {
            return TRUE;
        }
        rn = rn->next;
    } while (rn != pn);
    return FALSE;
}

int *findcurrorbits(schreier *gp, int k) {
    int i;
    schreier *sh;
    
    sh = gp;
    for (i = 0; i < k; i++) {
        sh = sh->next;
    }
    return sh->orbits;
}

int FirstNeighbour(int vtx, Candidate *Cand, Partition *Part, int* Markers, int mark, int *ngh, int n) {
    int *e_vtx;
    int i, k, deg;
    int ngh1, ngh2, cell1, cell2;
    
    k = 0;
    
    deg = TheGraph[vtx].d;
    e_vtx = TheGraph[vtx].e;
    
    if (deg == n-1) {
        return 0;
    }
    
    for (i=0; i<deg; i++) {
        if (Markers[e_vtx[i]] != mark) {
            cell1 = Part->inv[Cand->invlab[e_vtx[i]]];
            if (Part->cls[cell1] > 1) {
                ngh1 = e_vtx[i++];
                k++;
                break;
            }
        }
    }
    for (; i<deg; i++) {
        if (Markers[e_vtx[i]] != mark) {
            cell2 = Part->inv[Cand->invlab[e_vtx[i]]];
            if (Part->cls[cell2] > 1) {
                ngh2 = e_vtx[i];
                k++;
                break;
            }
        }
    }
    switch (k) {
        case 0:
            break;
            
        case 1:
            *ngh = ngh1;
            break;
            
        case 2:
            if (cell1 < cell2) {
                *ngh = ngh1;
            }
            else {
                *ngh = ngh2;
            }
            break;
            
        default:
            break;
    }
    return k;
}

int FixBase(int *fix, Candidate *Cand, int from, int to) {
    int i, j, k, go, nfix;
    TracesLevels *AuxLevel;
    
    AuxLevel = FirstLevel;
    nfix = j = 0;
    go = TRUE;
    for (i = from; i < to; i++) {
        k = Cand->lab[AuxLevel->tgtpos];
        AuxLevel = AuxLevel->next;
        if (go && (nfix < tv.nfix) && (fix[nfix] == k)) {
            j++;
        }
        else {
            fix[nfix] = k;
            if (go) go = FALSE;
        }
        nfix++;
    }
    tv.nfix = nfix;
    return j;
}

boolean FixedBase(int *fix, Candidate *Cand, int from, int to) {
    int i, k, nfix;
    
    nfix = 0;
    for (i = from; i < to; i++) {
        k = Cand->lab[Levels[i+1]->tgtpos];
        if (fix[nfix] != k) {
            return FALSE;
        }
        nfix++;
    }
    return TRUE;
}

int FreeList(Candidate *List, int cond) {
    Candidate *Temp;
    int conta = 0;
    int conta1 = 0;
    
    while (List) {
        if (List->do_it == cond) {
            conta1++;
        }
        conta++;
        Temp = List;
        if (List->lab) free(List->lab);
        if (List->invlab) free(List->invlab);
        List = List->next;
        free(Temp);
    }
    
    if (cond) {
        return conta1;
    }
    else {
        return conta;
    }
}

/* Check if the permutations in the list gens are automorphisms,
 * also set mark and refcount fields and initialise orbits. */
int given_gens(sparsegraph *g, permnode *gens, int *orbits, boolean digraph) {
    int m, n, norbs;
    permnode *pn;
    
    n = g->nv;
    norbs = n;
    
    if (!gens) return norbs;
    
    m = SETWORDSNEEDED(n);
    pn = gens;
    do {
        if (!isautom_swg((graph*)g, pn->p, digraph, m, n)) {
            fprintf(ERRFILE, "Input permutation is not an automorphism\n");
            exit(1);
        }
        norbs = orbjoin(orbits, pn->p, n);
        pn->mark = 1;
        pn->refcount = 0;
        pn = pn->next;
    } while (pn != gens);
    
    return norbs;
}

void grouporderplus(sparsegraph *sg_orig, Candidate *Cand, Partition *Part,
                    permnode **ring, double *grpsize1, int *grpsize2, int n) {
    
    int i, i1, j, j0, j2, k, k1, k2, w, w1, w2, c, c1, c2, n1, n2;
    int prev, step, start, counts, StInd, CyInd, cycnum;
    int tmp, temp, halfsize, nghcell, numvertices;
    int arg, val;
    
    searchtrie *TrieNode;
    int NSFCInd, ind;
    boolean do_ngh = FALSE;
    
    numvertices = n;
    memcpy(CanonIndices, IDENTITY_PERM, n*sizeof(int));
    memset(TreeNodes, 0, n*sizeof(int));
    
    TrieNode = CurrLevel->liststart->stnode;
    if (TrieNode->father) {
        VERBOSITY(2) {
            fprintf(outfile, "group structure: ");
            while (TrieNode->father) {
                if (Factorials[TrieNode->level]) {
                    if (color) {
                        fprintf(outfile, "\033[1;34m%d\033[0m (%d!) [%d], ", TrieNode->vtx+labelorg, TrieNode->index, TrieNode->name);
                    } else {
                        fprintf(outfile, "%d (%d!) [%d], ", TrieNode->vtx+labelorg, TrieNode->index, TrieNode->name);
                    }
                    factorial(grpsize1, grpsize2, TrieNode->index);
                } else {
                    if (TrieNode->father->name) {
                        if (color) {
                            fprintf(outfile, "\033[1;34m%d\033[0m (%d) [%d], ", TrieNode->vtx+labelorg, TrieNode->index, TrieNode->name);
                        } else {
                            fprintf(outfile, "%d (%d) [%d], ", TrieNode->vtx+labelorg, TrieNode->index, TrieNode->name);
                        }
                        MULTIPLY(tv.stats->grpsize1, tv.stats->grpsize2, TrieNode->index);
                    }
                    else {
                        temp = spinelementorbsize(tv.orbits, CurrLevel->liststart->lab+FirstLevel->tgtcell, FirstLevel->tgtsize, TrieNode->vtx);
                        MULTIPLY(*grpsize1, *grpsize2, temp);
                        if (color) {
                            fprintf(outfile, "\033[1;34m%d\033[0m (%d) [%d] ", TrieNode->vtx+labelorg, temp, TrieNode->name);
                        } else {
                            fprintf(outfile, "%d (%d) [%d] ", TrieNode->vtx+labelorg, temp, TrieNode->name);
                        }
                    }
                }
                TrieNode = TrieNode->father;
            }
            fprintf(outfile,"\n");
        }
        else {
            while (TrieNode->father) {
                if (Factorials[TrieNode->level]) {
                    factorial(grpsize1, grpsize2, TrieNode->index);
                } else {
                    if (TrieNode->father->name) {
                        MULTIPLY(tv.stats->grpsize1, tv.stats->grpsize2, TrieNode->index);
                    }
                    else {
                        temp = spinelementorbsize(tv.orbits, CurrLevel->liststart->lab+FirstLevel->tgtcell, FirstLevel->tgtsize, TrieNode->vtx);
                        MULTIPLY(*grpsize1, *grpsize2, temp);
                    }
                }
                TrieNode = TrieNode->father;
            }
        }
    }
    
    VERBOSITY(3) {
        fprintf(outfile,"[grp_ord: ");
        writegroupsize(outfile,*grpsize1,*grpsize2);
        fprintf(outfile,", cells: %d/%d]\n",Part->cells,n);
    }
    
    if (Part->cells < n) {
        
        if (!ti.deg_one) {
            memcpy(tv.graph->e, sg_orig->e, tv.graph->elen*sizeof(int));
            for (i=0; i<n; i++) {
                TheGraph[i].e = tv.graph->e + sg_orig->v[i];
            }
        }
        NSFCInd = 0;
        
        /* Trees */
        VERB_PRINT("TREES",4,FALSE)
        if (tv.options->getcanon && tv.preprocessed) {
            for (i = 0; i < n; i += Part->cls[i]) {
                if (Part->cls[i] == 1) {
                    tmp = Cand->lab[i];
                    if ((TheGraph[tmp].d >= 0) && (TheGraph[tmp].d < sg_orig->d[tmp])) {
                        for (j=i; j<i+Part->cls[i]; j++) {
                            MakeCanTree(Cand->lab[j], sg_orig, n, Cand, Part);
                        }
                    }
                }
            }
        }
        
        memset(SingNonSing, 0, n*sizeof(int));
        
        for (i = 0; i < n; i += Part->cls[i]) {
            if (Part->cls[i] > 1) {
                if (TheGraph[Cand->lab[i]].d > 2) {
                    for (j=i; j<i+Part->cls[i]; j++) {
                        SingNonSing[Cand->lab[j]] = 2;
                    }
                }
            }
            else {
                SingNonSing[Cand->lab[i]] = 1;
            }
        }
        
        for (i = 0; i < n; i += Part->cls[i]) {
            if (Part->cls[i] > 1) {
                if (TheGraph[Cand->lab[i]].d > 2) NonSingDegPlus1(Cand, Part, i);
                NSFCells[NSFCInd++] = i;
            }
            else {
                NonSingDegPlus2(Cand, Part, i);
                numvertices--;
            }
        }
        
        /* Degree 2 and at least one nghb with deg > 2 */
        VERB_PRINT("Deg2A",4,FALSE)
        
        SETMARK(StackMarkers, tv.stackmark)
        for (ind = 0; ind < NSFCInd; ind++) {
            i = NSFCells[ind];
            SETMARK(Markers, tv.mark)
            if (Part->cls[i] > 1) {
                tmp = Cand->lab[i];
                if ((TheGraph[tmp].d == 2) && ((TheGraph[TheGraph[tmp].e[0]].d > 2) || ((TheGraph[TheGraph[tmp].e[1]].d > 2)))) {
                    n1 = TheGraph[tmp].e[0];
                    n2 = TheGraph[tmp].e[1];
                    if (TheGraph[n1].d > 2) {
                        if (TheGraph[n2].d > 2) {
                            if (Cand->invlab[n1] < Cand->invlab[n2]) {
                                start = n1;
                            }
                            else {
                                start = n2;
                            }
                        }
                        else {
                            start = n1;
                        }
                    }
                    else {
                        start = n2;
                    }
                    counts = 0;
                    StInd = 0;
                    for (j=i; j<i+Part->cls[i]; j++) {
                        step = Cand->lab[j];
                        if (Markers[step] != tv.mark) {
                            prev = start;
                            counts++;
                            do {
                                Markers[step] = tv.mark;
                                PERMSTACK[StInd++] = step;
                                if (TheGraph[step].e[0] != prev) {
                                    prev = step;
                                    step = TheGraph[step].e[0];
                                }
                                else {
                                    prev = step;
                                    step = TheGraph[step].e[1];
                                }
                            } while (TheGraph[step].d == 2);
                            
                            if (TheGraph[step].d == 1) {
                                PERMSTACK[StInd++] = step;
                            }
                        }
                    }
                    
                    if (counts == Part->cls[i]) {
                        factorial(grpsize1, grpsize2, Part->cls[i]);
                        if (tv.permInd) ResetAutom(tv.permInd, n);
                        for (k=0; k<StInd/counts; k++) {
                            i1 = PERMSTACK[k];
                            for (j0=0; j0<counts-1; j0++) {
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                            }
                            SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                        }
                        SPECIALGENERATORS
                        if (counts > 2) {
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=0; k<StInd/counts; k++) {
                                i1 = PERMSTACK[k];
                                for (j0=0; j0<1; j0++) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                                }
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                            }
                            SPECIALGENERATORS
                        }
                    }
                    else {
                        factorial2(grpsize1, grpsize2, Part->cls[i]);
                        for (j=0; j<counts; j++) {
                            j0 = j*(StInd/counts);
                            k1 = (j+1)*(StInd/counts);
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=j0, i1=k1-1; k<k1; k++, i1--) {
                                SETPAIRSAUTANDTREE(PERMSTACK[k], PERMSTACK[i1])
                            }
                            SPECIALGENERATORS
                        }
                        if (counts > 1) {
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=0; k<StInd/counts; k++) {
                                i1 = PERMSTACK[k];
                                for (j0=0; j0<counts-1; j0++) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                                }
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                            }
                            SPECIALGENERATORS
                        }
                        if (counts > 2) {
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=0; k<StInd/counts; k++) {
                                i1 = PERMSTACK[k];
                                for (j0=0; j0<1; j0++) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                                }
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                            }
                            SPECIALGENERATORS
                        }
                    }
                    for (j=0; j<StInd; j++) {
                        Place(PERMSTACK[j], Cand, Part, TRUE);
                        if ((TheGraph[PERMSTACK[j]].d >= 0) && (TheGraph[PERMSTACK[j]].d < sg_orig->d[PERMSTACK[j]])) {
                            MakeCanTree(PERMSTACK[j], sg_orig, n, Cand, Part);
                        }
                    }
                }
            }
        }
        
        /* Degree 2 and at least one nghb with degree 1 */
        VERB_PRINT("DEG2B",4,FALSE)
        
        for (ind = 0; ind < NSFCInd; ind++) {
            SETMARK(Markers, tv.mark)
            i = NSFCells[ind];
            if (Part->cls[i] > 1) {
                tmp = Cand->lab[i];
                if ((TheGraph[tmp].d == 2) && ((TheGraph[TheGraph[tmp].e[0]].d == 1) || ((TheGraph[TheGraph[tmp].e[1]].d == 1)))) {
                    counts = 0;
                    StInd = 0;
                    for (j=i; j<i+Part->cls[i]; j++) {
                        step = Cand->lab[j];
                        if (Markers[step] != tv.mark) {
                            n1 = TheGraph[step].e[0];
                            n2 = TheGraph[step].e[1];
                            if (TheGraph[n1].d == 1) {
                                if (TheGraph[n2].d == 1) {
                                    if (Cand->invlab[n1] < Cand->invlab[n2]) {
                                        start = n1;
                                    }
                                    else {
                                        start = n2;
                                    }
                                }
                                else {
                                    start = n1;
                                }
                            }
                            else {
                                start = n2;
                            }
                            PERMSTACK[StInd++] = start;
                            prev = start;
                            counts++;
                            
                            do {
                                Markers[step] = tv.mark;
                                PERMSTACK[StInd++] = step;
                                if (TheGraph[step].e[0] != prev) {
                                    prev = step;
                                    step = TheGraph[step].e[0];
                                } else {
                                    prev = step;
                                    step = TheGraph[step].e[1];
                                }
                            } while (TheGraph[step].d == 2);
                            PERMSTACK[StInd++] = step;
                        }
                    }
                    
                    if (counts == Part->cls[i]) {
                        if (Part->inv[Cand->invlab[PERMSTACK[0]]] != Part->inv[Cand->invlab[PERMSTACK[StInd/counts-1]]]) {
                            factorial(grpsize1, grpsize2, Part->cls[i]);
                        }
                        else {
                            factorial2(grpsize1, grpsize2, 2*Part->cls[i]);
                            for (j=0; j<counts; j++) {
                                j0 = j*(StInd/counts);
                                k1 = (j+1)*(StInd/counts);
                                if (tv.permInd) ResetAutom(tv.permInd, n);
                                for (k=j0, i1=k1-1; k<k1; k++, i1--) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[k], PERMSTACK[i1])
                                }
                                SPECIALGENERATORS
                            }
                        }
                        if (tv.permInd) ResetAutom(tv.permInd, n);
                        for (k=0; k<StInd/counts; k++) {
                            i1 = PERMSTACK[k];
                            for (j0=0; j0<counts-1; j0++) {
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                            }
                            SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                        }
                        SPECIALGENERATORS
                        if (counts > 2) {
                            for (k=0; k<StInd/counts; k++) {
                                i1 = PERMSTACK[k];
                                for (j0=0; j0<1; j0++) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                                }
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                            }
                            SPECIALGENERATORS
                        }
                    }
                    else {
                        factorial2(grpsize1, grpsize2, Part->cls[i]);
                        for (j=0; j<counts; j++) {
                            j0 = j*(StInd/counts);
                            k1 = (j+1)*(StInd/counts);
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=j0, i1=k1-1; k<k1; k++, i1--) {
                                SETPAIRSAUTANDTREE(PERMSTACK[k], PERMSTACK[i1])
                            }
                            SPECIALGENERATORS
                        }
                        if (counts > 1) {
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=0; k<StInd/counts; k++) {
                                i1 = PERMSTACK[k];
                                for (j0=0; j0<counts-1; j0++) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                                }
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                            }
                            SPECIALGENERATORS
                        }
                        if (counts > 2) {
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (k=0; k<StInd/counts; k++) {
                                i1 = PERMSTACK[k];
                                for (j0=0; j0<1; j0++) {
                                    SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], PERMSTACK[(j0+1)*(StInd/counts)+k])
                                }
                                SETPAIRSAUTANDTREE(PERMSTACK[j0*(StInd/counts)+k], i1)
                            }
                            SPECIALGENERATORS
                        }
                    }
                    for (j=0; j<StInd; j++) {
                        Place(PERMSTACK[j], Cand, Part, TRUE);
                        if ((TheGraph[PERMSTACK[j]].d >= 0) && (TheGraph[PERMSTACK[j]].d < sg_orig->d[PERMSTACK[j]])) {
                            MakeCanTree(PERMSTACK[j], sg_orig, n, Cand, Part);
                        }
                    }
                }
            }
        }
        
        /* Cycles */
        VERB_PRINT("CYCLES",4,FALSE)
        
        for (ind = 0; ind < NSFCInd; ind++) {
            i = NSFCells[ind];
            SETMARK(Markers, tv.mark)
            if (Part->cls[i] > 1) {
                tmp = Cand->lab[i];
                if (TheGraph[tmp].d == 2) {
                    CyInd = StInd = cycnum = 0;
                    for (j=i; j<i+Part->cls[i]; j++) {
                        start = Cand->lab[j];
                        if (Markers[start] != tv.mark) {
                            counts = 1;
                            CYCLES[StInd] = start;
                            CYCOLR[StInd++] = Part->inv[Cand->invlab[start]];
                            Markers[start] = tv.mark;
                            k = Cand->invlab[TheGraph[start].e[0]];
                            k1 = Cand->invlab[TheGraph[start].e[1]];
                            if (Part->inv[k] < Part->inv[k1]) {
                                step = TheGraph[start].e[0];
                            }
                            else {
                                step = TheGraph[start].e[1];
                            }
                            prev = start;
                            do {
                                counts++;
                                Markers[step] = tv.mark;
                                CYCLES[StInd] = step;
                                CYCOLR[StInd++] = Part->inv[Cand->invlab[step]];
                                if (TheGraph[step].e[0] != prev) {
                                    prev = step;
                                    step = TheGraph[step].e[0];
                                }
                                else {
                                    prev = step;
                                    step = TheGraph[step].e[1];
                                }
                            } while (step != start);
                            CYLGTH[CyInd++] = counts;
                            cycnum++;
                        }
                    }
                    
                    CYCPOS[0] = 0;
                    for (j=1; j<CyInd; j++) {
                        CYCPOS[j] = CYCPOS[j-1]+CYLGTH[j-1];
                    }
                    memcpy(Work_Array, CYLGTH, CyInd*sizeof(int));
                    sort2ints(Work_Array, CYCPOS, CyInd);
                    
                    k = 0;
                    for (i1=0; i1<CyInd; i1++) {
                        k1 = CYCOLR[k];
                        k2 = CYCOLR[k+1];
                        for (j=1; j<=CYLGTH[i1]/2; j++) {
                            w1 = CYCOLR[j+k];
                            w2 = CYCOLR[j+1+k];
                            if ((w1 == k1) && (w2 == k2)) {
                                if (tv.permInd) ResetAutom(tv.permInd, n);
                                for (w=0; w<CYLGTH[i1]; w++) {
                                    if (CYCOLR[w+k] == CYCOLR[((w+j) % CYLGTH[i1]) + k]) {
                                        SETPAIRSAUTANDTREE(CYCLES[w+k], CYCLES[((w+j) % CYLGTH[i1]) + k])
                                    }
                                    else {
                                        break;
                                    }
                                }
                                if (w == CYLGTH[i1]) { SPECIALGENERATORS }
                                if (w == CYLGTH[i1]) {
                                    MULTIPLY(*grpsize1, *grpsize2, CYLGTH[i1]/j);
                                    break;
                                }
                            }
                        }
                        
                        if (Part->cls[k1] >= Part->cls[k2]) {
                            for (j=CYLGTH[i1]-1; j>0; j--) {
                                w1 = CYCOLR[j % CYLGTH[i1] + k];
                                w2 = CYCOLR[(j-1) % CYLGTH[i1] + k];
                                if ((w1 == k1) && (w2 == k2)) {
                                    if (tv.permInd) ResetAutom(tv.permInd, n);
                                    for (w=0; w<CYLGTH[i1]; w++) {
                                        SETPAIRSAUTANDTREE(CYCLES[w+k], CYCLES[((j-w+(w>j)*CYLGTH[i1]) % CYLGTH[i1]) + k])
                                    }
                                    SPECIALGENERATORS
                                    MULTIPLY(*grpsize1, *grpsize2, 2);
                                    break;
                                }
                            }
                        }
                        else {
                            j=CYLGTH[i1]-1;
                            w2 = CYCOLR[j % CYLGTH[i1] + k];
                            if (w2 == k2) {
                                if (tv.permInd) ResetAutom(tv.permInd, n);
                                for (w=1; w<CYLGTH[i1]; w++) {
                                    SETPAIRSAUTANDTREE(CYCLES[w+k], CYCLES[CYLGTH[i1]-w+k])
                                }
                                SPECIALGENERATORS
                                MULTIPLY(*grpsize1, *grpsize2, 2);
                            }
                        }
                        k += CYLGTH[i1];
                    }
                    k = 0;
                    for (i1=0; i1<CyInd; i1++) {
                        if (CYLGTH[i1] > 0) {
                            CYMULT[0] = k;
                            k1 = k;
                            counts = 1;
                            for (j0=i1+1; j0<CyInd; j0++) {
                                k1 += abs(CYLGTH[j0]);
                                if (CYLGTH[j0] == CYLGTH[i1]) {
                                    CYMULT[counts++] = k1;
                                    CYLGTH[j0] = -CYLGTH[j0];
                                }
                            }
                            if (counts > 1) {
                                if (tv.permInd) ResetAutom(tv.permInd, n);
                                for (j0=0; j0<CYLGTH[i1]; j0++) {
                                    for (j2 = 0; j2<counts-1; j2++) {
                                        SETPAIRSAUTANDTREE(CYCLES[CYMULT[j2]+j0], CYCLES[CYMULT[j2+1]+j0])
                                    }
                                    SETPAIRSAUTANDTREE(CYCLES[CYMULT[j2]+j0], CYCLES[CYMULT[0]+j0])
                                }
                                SPECIALGENERATORS
                                if (counts > 2) {
                                    if (tv.permInd) ResetAutom(tv.permInd, n);
                                    for (j0=0; j0<CYLGTH[i1]; j0++) {
                                        SETPAIRSAUTANDTREE(CYCLES[CYMULT[1]+j0], CYCLES[CYMULT[0]+j0])
                                        if (ti.build_autom) {
                                            SETPAIRSAUT(CYCLES[CYMULT[0]+j0], CYCLES[CYMULT[1]+j0])
                                        }
                                        MakeTree(CYCLES[CYMULT[0]+j0], CYCLES[CYMULT[1]+j0], sg_orig, n, FALSE);
                                    }
                                    SPECIALGENERATORS
                                }
                                factorial(grpsize1, grpsize2, counts);
                            }
                        }
                        k += abs(CYLGTH[i1]);
                        CYLGTH[i1] = -CYLGTH[i1];
                    }
                    
                    for (c1=0; c1<CyInd; c1++) {
                        c = CYCPOS[c1]+Work_Array[c1];
                        for (c2=CYCPOS[c1]; c2<c; c2++) {
                            Place(CYCLES[c2], Cand, Part, TRUE);
                            if ((TheGraph[CYCLES[c2]].d >= 0) && (TheGraph[CYCLES[c2]].d < sg_orig->d[CYCLES[c2]])) {
                                MakeCanTree(CYCLES[c2], sg_orig, n, Cand, Part);
                            }
                        }
                    }
                }
            }
        }
        
        /* Degree 1, and nghb too */
        VERB_PRINT("DEG1-DEG1",4,FALSE)
        
        SETMARK(Markers, tv.mark)
        for (ind = 0; ind < NSFCInd; ind++) {
            i = NSFCells[ind];
            if (Part->cls[i] > 1) {
                tmp = Cand->lab[i];
                if ((TheGraph[tmp].d == 1) && (TheGraph[TheGraph[tmp].e[0]].d == 1) && (i == Part->inv[Cand->invlab[TheGraph[tmp].e[0]]])) {
                    factorial2(grpsize1, grpsize2, Part->cls[i]);
                    /* the cell has size two */
                    if (Part->cls[i] == 2) {
                        val = Cand->lab[i+1];
                        if (tv.permInd) ResetAutom(tv.permInd, n);
                        arg = tmp;
                        SETPAIRSAUTANDTREE(arg, val)
                        SETPAIRSAUTANDTREE(val, arg)
                        SPECIALGENERATORS
                    }
                    else {
                        /* the cell has size greater than two */
                        if (tv.permInd) ResetAutom(tv.permInd, n);
                        SETMARK(Markers, tv.mark)
                        halfsize = Part->cls[i]/2;
                        i1 = 0;
                        for (j=i; j<i+Part->cls[i]; j++) {
                            if (Markers[Cand->lab[j]] != tv.mark) {
                                Markers[TheGraph[Cand->lab[j]].e[0]] = tv.mark;
                                PERMSTACK[i1] = Cand->lab[j];
                                PERMSTACK[i1+halfsize] = TheGraph[Cand->lab[j]].e[0];
                                i1++;
                            }
                        }
                        temp = PERMSTACK[0];
                        for (j=0; j<Part->cls[i]-1; j++) {
                            SETPAIRSAUTANDTREE(PERMSTACK[j], PERMSTACK[j+1])
                        }
                        SETPAIRSAUTANDTREE(PERMSTACK[j], temp)
                        SPECIALGENERATORS
                        if (tv.permInd) ResetAutom(tv.permInd, n);
                        memmove(PERMSTACK+halfsize, PERMSTACK+halfsize+1, (halfsize-1)*sizeof(int));
                        temp = PERMSTACK[1];
                        for (j=1; j<Part->cls[i]-2; j++) {
                            SETPAIRSAUTANDTREE(PERMSTACK[j], PERMSTACK[j+1])
                        }
                        SETPAIRSAUTANDTREE(PERMSTACK[j], temp)
                        SPECIALGENERATORS
                    }
                    
                    SETMARK(Markers, tv.mark)
                    for (j=i; j<i+Part->cls[i]; j++) {
                        temp = Cand->lab[j];
                        if (Markers[temp] != tv.mark) {
                            if ((TheGraph[temp].d >= 0) && (TheGraph[temp].d < sg_orig->d[temp])) {
                                MakeCanTree(temp, sg_orig, n, Cand, Part);
                            }
                            tmp = Cand->lab[j+1];
                            Markers[TheGraph[temp].e[0]] = tv.mark;
                            i1 = Cand->invlab[TheGraph[temp].e[0]];
                            Cand->lab[j+1] = TheGraph[temp].e[0];
                            
                            if ((TheGraph[TheGraph[temp].e[0]].d >= 0) && (TheGraph[TheGraph[temp].e[0]].d < sg_orig->d[TheGraph[temp].e[0]])) {
                                MakeCanTree(TheGraph[temp].e[0], sg_orig, n, Cand, Part);
                            }
                            Cand->invlab[TheGraph[temp].e[0]] = j+1;
                            Cand->lab[i1] = tmp;
                            Cand->invlab[tmp] = i1;
                        }
                    }
                }
            }
        }
        
        /* Degree 0 */
        VERB_PRINT("DEG0",4,FALSE)
        for (ind = 0; ind < NSFCInd; ind++) {
            i = NSFCells[ind];
            if (Part->cls[i] > 1) {
                tmp = Cand->lab[i];
                if ((TheGraph[0].e != NULL) && (TheGraph[tmp].d != 0) && (TheGraph[tmp].d != numvertices-1))
                    nghcell = Part->inv[Cand->invlab[TheGraph[tmp].e[0]]]; else nghcell = i;
                if ((TheGraph[tmp].d == 0) ||
                    ((TheGraph[tmp].d == numvertices-1) && (TheGraph[tmp].d > 2)) ||
                    ((TheGraph[tmp].d == 1) && (TheGraph[TheGraph[tmp].e[0]].d == 1) && (i < nghcell))) {
                    do_ngh = FALSE;
                    if ((TheGraph[tmp].d == 1) && (TheGraph[TheGraph[tmp].e[0]].d == 1) && (i != nghcell)) {
                        do_ngh = TRUE;
                    }
                    if (tv.permInd) ResetAutom(tv.permInd, n);
                    for (j=i; j<i+Part->cls[i]-1; j++) {
                        arg = Cand->lab[j];
                        val = Cand->lab[j+1];
                        SETPAIRSAUTANDTREE(arg, val)
                        if (do_ngh) {
                            SETPAIRSAUTANDTREE(TheGraph[arg].e[0], TheGraph[val].e[0])
                            
                        }
                    }
                    arg = Cand->lab[j];
                    val = tmp;
                    SETPAIRSAUTANDTREE(arg, val)
                    if (do_ngh) {
                        SETPAIRSAUTANDTREE(TheGraph[arg].e[0], TheGraph[val].e[0])
                    }
                    SPECIALGENERATORS
                    if (Part->cls[i] > 2) {
                        if (tv.permInd) ResetAutom(tv.permInd, n);
                        arg = tmp;
                        val = Cand->lab[i+1];
                        SETPAIRSAUTANDTREE(arg, val)
                        if (do_ngh) {
                            SETPAIRSAUTANDTREE(TheGraph[arg].e[0], TheGraph[val].e[0])
                        }
                        arg = Cand->lab[i+1];
                        val = tmp;
                        SETPAIRSAUTANDTREE(arg, val)
                        if (do_ngh) {
                            SETPAIRSAUTANDTREE(TheGraph[arg].e[0], TheGraph[val].e[0])
                        }
                        SPECIALGENERATORS
                    }
                    factorial(grpsize1, grpsize2, Part->cls[i]);
                    if (do_ngh) {
                        for (j=i; j<i+Part->cls[i]; j++) {
                            temp = TheGraph[Cand->lab[j]].e[0];
                            Cand->lab[nghcell] = temp;
                            Cand->invlab[temp] = nghcell;
                            nghcell++;
                        }
                    }
                    
                    k = i+Part->cls[i];
                    for (j=i; j<k; j++) {
                        Place(Cand->lab[j], Cand, Part, TRUE);
                        if ((TheGraph[Cand->lab[j]].d >= 0) && (TheGraph[Cand->lab[j]].d < sg_orig->d[Cand->lab[j]])) {
                            MakeCanTree(Cand->lab[j], sg_orig, n, Cand, Part);
                            if (do_ngh) {
                                MakeCanTree(TheGraph[Cand->lab[j]].e[0], sg_orig, n, Cand, Part);
                            }
                        }
                    }
                }
            }
        }
        
    }
    
    /* Orbit Count */
    SETMARK(Markers, tv.mark)
    i1=0;
    for (c1=0; c1<n; c1++) {
        if (Markers[tv.orbits[c1]] != tv.mark) {
            i1++;
            Markers[tv.orbits[c1]] = tv.mark;
        }
    }
    tv.stats->numorbits = i1;
    return;
}

void Index_update(Candidate *CurrCand, searchtrie *TreeNode, int search_vtx) {
    
    VERB_PRINT("I_UPD",3,FALSE)
    
    TreeNode = CurrCand->stnode;
    if (TreeNode->first_child) {
        TreeNode = TreeNode->first_child;
        while (TreeNode) {
            if (TreeNode->vtx == search_vtx) {
                break;
            }
            TreeNode = TreeNode->next_sibling;
        }
        if (TreeNode) {
            while (TreeNode->goes_to) {
                TreeNode = TreeNode->goes_to;
            }
            TreeNode->index++;
            VERBOSITY(4) Print_Index(TreeNode,14);
        }
    }
}

void Individualize(Partition *Part, Candidate *Cand, int vertex, int cell, int which_kind) {
    int i, j, pos;
    
    VERB_PRINT("IND",3,FALSE)
    VERBOSITY(3) {
        fprintf(outfile,"[%d] ",vertex);
    }
    
    VERBOSITY(2) {
        if (which_kind > 2) {
            if ((ExpathLevel->level - NextLevel->level >= 2) && (TCellLevel->level - ExpathLevel->level > 2)) {
                if (ExpathLevel->level - NextLevel->level == 2) {
                    fprintf(outfile,"... ");
                }
            } else {
                if (color) {
                    fprintf(outfile, "\033[0;34m%d\033[0m ", vertex+labelorg);
                    if (ExpathLevel->level != TCellLevel->level) {
                        fprintf(outfile, "(K%d) ", Cand->code);
                    }
                } else {
                    fprintf(outfile, "%d ", vertex+labelorg);
                    if (ExpathLevel->level != TCellLevel->level) {
                        fprintf(outfile, "(K%d) ", Cand->code);
                    }            }
            }
        }
    }
    
    Cand->do_it = TRUE;
    pos = cell+Part->cls[cell]-1;
    if (Part->cls[cell] > 1) {
        Part->cells++;
        Part->cls[cell]--;
        Part->cls[pos] = 1;
    }
    Part->inv[pos] = pos;
    j = Cand->lab[pos];
    i = Cand->invlab[vertex];
    Cand->lab[pos] = vertex;
    Cand->invlab[vertex] = pos;
    Cand->lab[i] = j;
    Cand->invlab[j] = i;
    return;
}

void Initialize_Traces_Variables(TracesOptions *options_arg,
                                 TracesStats *stats_arg, int *orbits_arg,
                                 sparsegraph *g_arg, sparsegraph *canong_arg,
                                 int n) {
    tv.augmented_cells = n;
    tv.tcell_lev = 0;
    tv.cangraph = canong_arg;
    tv.compstage = 0;
    tv.finalnumcells = n;
    tv.gotonode = NULL;
    tv.group_lev = 0;
    tv.input_graph = tv.graph = g_arg;
    tv.linelgth = 0;
    tv.name = 0;
    tv.keptname = 0;
    tv.nfix = 0;
    tv.options = options_arg;
    tv.orbits = orbits_arg;
    tv.permInd = 0;
    tv.preprocessed = 0;
    tv.maxdeg = 0;
    tv.mindeg = n;
    tv.explev_done = n;
    tv. cell_ngh = -1;
    
    if (tv.options->generators || tv.options->writeautoms || tv.options->userautomproc)
        ti.build_autom = TRUE;
    else
        ti.build_autom = FALSE;
    
    if (tv.options->verbosity > 9) {
        tv.options->verbosity = tv.options->verbosity % 10;
        tv.options->hidden_verbosity = 1;
    } else {
        tv.options->hidden_verbosity = 0;
    }
    
    switch (tv.options->strategy) {
        case 0:
            TARGETCELL = &TargetCell;
            ti.use_trace = FALSE;
            ti.use_checkmatching = FALSE;
            break;
        case 1:
            TARGETCELL = &TargetCell_WL2;
            ti.use_trace = FALSE;
            ti.use_checkmatching = FALSE;
            break;
        case 2:
            TARGETCELL = &TargetCell_WL2_Plus;
            ti.use_trace = FALSE;
            ti.use_checkmatching = FALSE;
            break;
        case 3:
            TARGETCELL = &TargetCell_Ngh;
            ti.use_trace = FALSE;
            ti.use_checkmatching = FALSE;
            break;
            //        case 10:
            //            TARGETCELL = &TargetCell;
            //            ti.use_trace = TRUE;
            //            ti.use_checkmatching = FALSE;
            //            break;
        case 11:
            TARGETCELL = &TargetCell_WL2;
            ti.use_trace = TRUE;
            ti.use_checkmatching = FALSE;
            break;
            //        case 12:
            //            TARGETCELL = &TargetCell_WL2_Plus;
            //            ti.use_trace = TRUE;
            //            ti.use_checkmatching = FALSE;
            //            break;
        case 100:
            TARGETCELL = &TargetCell;
            ti.use_trace = FALSE;
            ti.use_checkmatching = TRUE;
            break;
        case 101:
            TARGETCELL = &TargetCell_WL2;
            ti.use_trace = FALSE;
            ti.use_checkmatching = TRUE;
            break;
        case 102:
            TARGETCELL = &TargetCell_WL2_Plus;
            ti.use_trace = FALSE;
            ti.use_checkmatching = TRUE;
            break;
            //        case 110:
            //            TARGETCELL = &TargetCell;
            //            ti.use_trace = TRUE;
            //            ti.use_checkmatching = TRUE;
            //            break;
            //        case 111:
            //            TARGETCELL = &TargetCell_WL2;
            //            ti.use_trace = TRUE;
            //            ti.use_checkmatching = TRUE;
            //            break;
            //        case 112:
            //            TARGETCELL = &TargetCell_WL2_Plus;
            //            ti.use_trace = TRUE;
            //            ti.use_checkmatching = TRUE;
            //            break;
        default:
            TARGETCELL = &TargetCell;
            ti.use_trace = FALSE;
            ti.use_checkmatching = FALSE;
            break;
    }
    
    tv.stats = stats_arg;
    tv.mark = tv.stackmark = tv.treemark = tv.autmark = tv.markcell1 = tv.markcell2 = NAUTY_INFINITY-1;
    VERBOSITY(1) {
        tv.digits = (int)log10(n)+1;
        sprintf(tv.digstring, "%s%dd ", "%", tv.digits);
    }
    tvc.conta0 = tvc.conta1 = tvc.conta2 = tvc.conta3 = tvc.conta4 = tvc.conta5 = tvc.conta6 = tvc.conta7 = tvc.contatc = tvc.specialgens = 0;
    
    /* boolean variables */
    ti.deg_one = FALSE;
    ti.first_matching = FALSE;
    ti.identitygroup = TRUE;
    ti.minimalinorbits = FALSE;
    ti.regular = FALSE;
    ti.thegraphisparse = TRUE;
    ti.thegrouphaschanged = FALSE;
    ti.useTempOrbits1 = FALSE;
    ti.useTempOrbits2 = FALSE;
    ti.cand_found = FALSE;
}

void Initialize_Level_Structure (Candidate *CurrCand, Partition *CurrPart, int n) {
    VERB_PRINT("ILS",3,FALSE)
    
    CurrLevel->tgtcell = CurrLevel->tgtpos = 0;
    CurrLevel->tgtsize = CurrLevel->tgtend = n;
    CurrLevel->tgtfrom = NULL;
    CurrLevel->singstart = CurrLevel->singend = 0;
    CurrLevel->longtrace_end = 0;
    CurrLevel->liststart = CurrLevel->listend = CurrCand;
    CurrLevel->levelcounter = 1;
    CurrLevel->keptcounter = 1;
    CurrLevel->updates = 1;
    CurrLevel->next = NULL;
    return;
}

void Initialize_Traces_Statistics (TracesStats *stats_arg, int n) {
    stats_arg->grpsize1 = 1;
    stats_arg->grpsize2 = 0;
    stats_arg->numorbits = n;
    stats_arg->treedepth= 0;
    stats_arg->numgenerators = 0;
    stats_arg->numnodes = 1;
    stats_arg->errstatus = 0;
    stats_arg->interrupted = 0;
    stats_arg->canupdates = 0;
    stats_arg->peaknodes = 0;
}

void Initialize_Traces_Time_Variables () {
    tvc.autchk = 0;
    tvc.expaths = 0;
    tvc.schreier1 = 0;
    tvc.schreier2 = 0;
    tvc.schreier3 = 0;
}

boolean isautom_swg(graph *g, int *p, boolean digraph, int m, int n)
{
    int *d,*e, *w;
    size_t *v;
    int i,pi,di,ind;
    size_t vi,vpi,j;
    
    if (tv.options->weighted) SWG_VDE(g, v, d, e, w);
    else SG_VDE(g, v, d, e);
    
    for (i = 0; i < n; ++i)
        if (p[i] != i)
        {
            pi = p[i];
            di = d[i];
            if (d[pi] != di) return FALSE;
            
            vi = v[i];
            vpi = v[pi];
            SETMARK(AutMarkers, tv.autmark)
            if (tv.options->weighted) {
                memset(AutWeights,0,n*sizeof(int));
                for (j = 0; j < di; ++j) {
                    ind = p[e[vi+j]];
                    AutMarkers[ind] = tv.autmark;
                    AutWeights[ind] = w[vi+j];
                }
                for (j = 0; j < di; ++j) {
                    ind = e[vpi+j];
                    if (AutMarkers[ind] != tv.autmark) return FALSE;
                    else if (AutWeights[ind] != w[vpi+j]) return FALSE;
                }
            } else {
                for (j = 0; j < di; ++j) AutMarkers[p[e[vi+j]]] = tv.autmark;
                for (j = 0; j < di; ++j) if (AutMarkers[e[vpi+j]] != tv.autmark) {
                    return FALSE;
                }
            }
        }
    
    return TRUE;
}

boolean isautom_swg_pair(graph *g, int *p, boolean digraph, int m, int n) {
    int *d, *e, *w;
    size_t *v;
    int i, k, pi, di, ind;
    size_t vi, vpi, j;
    
    tvc.conta7++;
    if (tv.options->weighted) SWG_VDE(g, v, d, e, w);
    else SG_VDE(g, v, d, e);
    
    for (k = 0; k < tv.permInd; ++k)
    {
        i = PrmPairs[k].arg;
        pi = p[i];
        di = d[i];
        if (d[pi] != di) return FALSE;
        
        vi = v[i];
        vpi = v[pi];
        
        SETMARK(AutMarkers, tv.autmark)
        if (tv.options->weighted) {
            memset(AutWeights,0,n*sizeof(int));
            for (j = 0; j < di; ++j) {
                ind = p[e[vi+j]];
                AutMarkers[ind] = tv.autmark;
                AutWeights[ind] = w[vi+j];
            }
            for (j = 0; j < di; ++j) {
                ind = e[vpi+j];
                if (AutMarkers[ind] != tv.autmark) return FALSE;
                else if (AutWeights[ind] != w[vpi+j]) return FALSE;
            }
        } else {
            for (j = 0; j < di; ++j) {
                AutMarkers[p[e[vi+j]]] = tv.autmark;
            }
            for (j = 0; j < di; ++j) {
                if (AutMarkers[e[vpi+j]] != tv.autmark) {
                    return FALSE;
                }
            }
        }
    }
    
    return TRUE;
}

boolean lookup(searchtrie *t) {
    searchtrie *TreeNode;
    
    TreeNode = t;
    while (TreeNode->level >= 1) {
        if (TreeNode->goes_to) {
            return FALSE;
        }
        TreeNode = TreeNode->father;
    }
    return TRUE;
}

void MakeCanTree(int v1, sparsegraph *sg_orig, int n, Candidate *Cand, Partition *Part) {
    int ind, vtx, ngh, trind, deg0, deg1;
    size_t j1;
    int *sge1;
    
    trind = 1;
    ind = 0;
    TreeStack[0] = v1;
    SETMARK(TreeMarkers, tv.treemark);
    
    while (ind < trind) {
        vtx = TreeStack[ind++];
        if (TreeNodes[vtx]) {
            return;
        }
        
        if (TheGraph[vtx].d == -1) {
            Place(vtx, Cand, Part, TRUE);
            TreeNodes[vtx] = TRUE;
        }
        
        TreeMarkers[vtx] = tv.treemark;
        deg0 = maxint(TheGraph[vtx].d, 0);
        deg1 = sg_orig->d[vtx];
        sge1 = TheGraph[vtx].e;
        
        for (j1 = deg0; j1 < deg1; j1++) {
            ngh = sge1[j1];
            if ((TheGraph[ngh].d == -1) && (TreeMarkers[ngh] != tv.treemark)) {
                TreeStack[trind++] = ngh;
            }
        }
    }
    return;
}

void MakeDiscrete(Partition *Part, int cell) {
    int i, k;
    
    VERB_PRINT("MK_DISC",3,FALSE)
    Part->cells += (Part->cls[cell] - 1);
    k = cell + Part->cls[cell];
    
    for (i = cell; i < k; i++) {
        Part->cls[i] = 1;
        Part->inv[i] = i;
        Singletons[NextLevel->singend++] = i;
    }
}

void MakeTree(int v1, int v2, sparsegraph *sg, int n, boolean forceautom) {
    int ind, vtx1, vtx2, ngh1, ngh2, trind, deg0, deg1;
    size_t j1;
    int *sge1, *sge2;
    boolean build_autom;
    
    VERB_PRINT("MKT",3,FALSE)
    
    if (v1 == v2) return;
    build_autom = ti.build_autom || forceautom;
    trind = 2;
    ind = 0;
    TreeStack[0] = v1;
    TreeStack[1] = v2;
    SETMARK(TreeMarkers, tv.treemark);
    
    while (ind < trind) {
        vtx1 = TreeStack[ind++];
        vtx2 = TreeStack[ind++];
        
        TreeMarkers[vtx1] = tv.treemark;
        TreeMarkers[vtx2] = tv.treemark;
        
        deg0 = maxint(TheGraph[vtx1].d, 0);
        deg1 = sg->d[vtx1];
        sge1 = TheGraph[vtx1].e;
        sge2 = TheGraph[vtx2].e;
        for (j1 = deg0; j1 < deg1; j1++) {
            ngh1 = sge1[j1];
            ngh2 = sge2[j1];
            if ((TreeMarkers[ngh1] != tv.treemark) && (ngh1 != ngh2)) {
                TreeStack[trind++] = ngh1;
                TreeStack[trind++] = ngh2;
                if (ngh1 != ngh2) {
                    if (build_autom) {
                        AUTPERM[ngh1] = ngh2;
                        PrmPairs[tv.permInd].arg = ngh1;
                        PrmPairs[tv.permInd].val = ngh2;
                        tv.permInd++;
                    }
                    orbjoin_sp_pair(tv.orbits, OrbList, n,
                                    ngh1, ngh2, &tv.stats->numorbits);
                }
            }
        }
    }
    return;
}

int maxint(int u, int v) {
    if (u > v) {
        return u;
    }
    else {
        return v;
    }
}

int minint(int u, int v) {
    if (u < v) {
        return u;
    }
    else {
        return v;
    }
}

int NextNeighbour(int vtx, Candidate *Cand, Partition *Part, int* Markers, int mark, int *ngh, int n) {
    int *e_vtx;
    int i, deg;
    int cell1;
    
    deg = TheGraph[vtx].d;
    e_vtx = TheGraph[vtx].e;
    
    if (deg == n-1) {
        return 0;
    }
    
    for (i=0; i<deg; i++) {
        if (Markers[e_vtx[i]] != mark) {
            cell1 = Part->inv[Cand->invlab[e_vtx[i]]];
            if (Part->cls[cell1] > 1) {
                *ngh = e_vtx[i];
                break;
            }
        }
    }
    if (i<deg) return 1; else return 0;
}

int NonSingDeg(int vtx, Candidate *Cand, Partition *Part) {
    int *e_vtx;
    int i, deg, retdeg;
    
    retdeg = TheGraph[vtx].d;
    deg = retdeg;
    e_vtx = TheGraph[vtx].e;
    for (i=0; i<deg; i++) {
        if (Part->cls[Part->inv[Cand->invlab[e_vtx[i]]]] == 1) {
            retdeg--;
        }
    }
    return retdeg;
}

int NonSingDegPlus1(Candidate *Cand, Partition *Part, int cell) {
    
    int *e_vtx;
    int vtx, sing;
    int i, j, deg, retdeg, n, singcount;
    
    n = tv.input_graph->nv;
    singcount = 0;
    
    SETMARK(StackMarkers, tv.stackmark)
    
    for (j=cell; j<cell+Part->cls[cell]; j++) {
        vtx = Cand->lab[j];
        deg = TheGraph[vtx].d;
        retdeg = 0;
        e_vtx = TheGraph[vtx].e;
        
        for (i=0; i<deg; i++) {
            if (SingNonSing[e_vtx[i]] != 1) {
                e_vtx[retdeg++] = e_vtx[i];
            }
            else {
                if (StackMarkers[e_vtx[i]] != tv.stackmark) {
                    sing = e_vtx[i];
                    WorkArray2[singcount] = Part->inv[Cand->invlab[sing]];
                    Work_Array[singcount++] = sing;
                    StackMarkers[e_vtx[i]] = tv.stackmark;
                }
            }
        }
        if (j == cell) {
            sort2ints(WorkArray2, Work_Array, singcount);
        }
        if (deg != retdeg) {
            memcpy(e_vtx+retdeg, Work_Array, singcount*sizeof(int));
            TheGraph[vtx].d = retdeg;
        }
    }
    return retdeg;
}

void NonSingDegPlus2(Candidate *Cand, Partition *Part, int cell) {
    
    int sing;
    int k, deg1, singdeg, singcount;
    
    singcount = 0;
    
    sing = Cand->lab[cell];
    singdeg = 0;
    deg1 = TheGraph[sing].d;
    
    for (k=0; k<deg1; k++) {
        if (SingNonSing[TheGraph[sing].e[k]] != 2) {
            if (k != singdeg) {
                TheGraph[sing].e[singdeg] = TheGraph[sing].e[k];
            }
            singdeg++;
        }
    }
    TheGraph[sing].d = singdeg;
}

void orbjoin_sp_pair(int *orbits, int *list, int n, int u, int v, int *numorbs) {
    int j1, j2, k1, k2;
    
    j1 = orbits[u];
    while (orbits[j1] != j1) j1 = orbits[j1];
    j2 = orbits[v];
    while (orbits[j2] != j2) j2 = orbits[j2];
    
    if (j1 != j2) {
        k1 = j1;
        k2 = j2;
        if (k1 < k2) {
            (*numorbs)--;
            while (list[j2] != k2) {
                orbits[j2] = k1;
                j2 = list[j2];
            }
            orbits[j2] = k1;
            k1 = list[k1];
            list[j2] = k1;
            list[j1] = k2;
        }
        else if (k1 > k2) {
            (*numorbs)--;
            while (list[j1] != k1) {
                orbits[j1] = k2;
                j1 = list[j1];
            }
            orbits[j1] = k2;
            k2 = list[k2];
            list[j1] = k2;
            list[j2] = k1;
        }
    }
    return;
}

void orbjoin_sp_perm(int *orbits, int *map, int *list, int n, int *numorbs) {
    int i, j1, j2, k1, k2;
    
    for (i = 0; i < n; ++i)
        if (map[i] != i)
        {
            j1 = orbits[i];
            while (orbits[j1] != j1) j1 = orbits[j1];
            j2 = orbits[map[i]];
            while (orbits[j2] != j2) j2 = orbits[j2];
            k1 = j1;
            k2 = j2;
            if (k1 < k2) {
                (*numorbs)--;
                while (OrbList[j2] != k2) {
                    orbits[j2] = k1;
                    j2 = OrbList[j2];
                }
                orbits[j2] = k1;
                k1 = OrbList[k1];
                OrbList[j2] = k1;
                OrbList[j1] = k2;
            }
            else if (k1 > k2) {
                (*numorbs)--;
                while (OrbList[j1] != k1) {
                    orbits[j1] = k2;
                    j1 = OrbList[j1];
                }
                orbits[j1] = k2;
                k2 = OrbList[k2];
                OrbList[j1] = k2;
                OrbList[j2] = k1;
            }
        }
}

struct Partition *NewPartition(int n) {
    struct Partition *P;
    
    P = malloc(sizeof(*(P)));
    if (P == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    P->cls = malloc(n*sizeof(int));
    if (P->cls == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    P->inv = malloc(n*sizeof(int));
    if (P->inv == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    memset(P->cls,0,n*sizeof(int));
    P->cls[0] = n;
    P->code = -1;
    P->cells = 0;
    P->refcode = 0;
    return P;
}

struct Candidate *NewCandidate(int n, Candidate **GarbList, int Mrk) {
    struct Candidate *Cand;
    
    if (*GarbList) {
        Cand = *GarbList;
        *GarbList = (*GarbList)->next;
    }
    else {
        Cand = malloc(sizeof(*Cand));
        if (Cand == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
        Cand->lab = malloc(n*sizeof(*Cand->lab));
        if (Cand->lab == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
        Cand->invlab = malloc(n*sizeof(*Cand->invlab));
        if (Cand->invlab == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
    }
    Cand->do_it = Mrk;
    Cand->code = 0;
    Cand->next = NULL;
    Cand->next_samecode = NULL;
    Cand->next_samesingcode = NULL;
    Cand->stnode = NULL;
    Cand->sortedlab = FALSE;
    return Cand;
}

struct TracesLevels *NewLevel(TracesLevels *PLevel, int Lev, int n) {
    struct TracesLevels *TLevel;
    
    VERB_PRINT("NWLV",3,FALSE);
    
    TLevel = malloc(sizeof(TracesLevels));
    if (TLevel == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    TLevel->liststart = TLevel->listend = NULL;
    TLevel->level = Lev;
    TLevel->part = NULL;
    TLevel->next = NULL;
    TLevel->prev = PLevel;
    TLevel->longtrace_end = 0;
    TLevel->trace_info = 0;
    TLevel->index = 0;
    TLevel->levelcounter = 0;
    TLevel->keptcounter = 0;
    TLevel->tgtsize= TLevel->tgtcell = TLevel->tgtpos = n;
    TLevel->first_expath_lgh = TLevel->short_expath_lgh = n;
    
    return TLevel;
}

void Free_Level(TracesLevels *Level) {
    TracesLevels *AuxLevel1, *AuxLevel2;
    
    AuxLevel1 = Level;
    while (AuxLevel1) {
        AuxLevel2 = AuxLevel1->next;
        if (AuxLevel1->part) Free_Part(AuxLevel1->part);
        if (AuxLevel1->liststart) {
            FreeList(AuxLevel1->liststart, TRUE);
            AuxLevel1->liststart = AuxLevel1->listend = NULL;
        }
        free(AuxLevel1);
        AuxLevel1 = AuxLevel2;
    }
}

void Levels_dump(int n, boolean print_part) {
    int i;
    Candidate *Cand;
    TracesLevels *TLevel;
    
    TLevel = RootLevel;
    fprintf(outfile,"---------------\n");
    while (TLevel) {
        fprintf(outfile, "Levels[%d] tgtcell: %d (size %d, pos %d), indvtx: %d, singstart: %d, singend: %d, index: %d",
                TLevel->level,
                TLevel->tgtcell, TLevel->tgtsize,TLevel->tgtpos, TLevel->indvtx+labelorg,TLevel->singstart, TLevel->singend,TLevel->index);
        if (TLevel->part && print_part) {
            i=0;
            fprintf(outfile, ", cells: %d, code: %d\ncellstarts: ", TLevel->part->cells, TLevel->part->code);
            while (i<n) {
                fprintf(outfile," %d",i);
                i+=TLevel->part->cls[i];
            }
            fprintf(outfile,"\n");
            if (TLevel->liststart)
                PrintPartition(TLevel->liststart->lab, TLevel->part->cls, n, labelorg, TRUE, TRUE, TRUE);
        } else {
            fprintf(outfile,"\n");
        }
        Cand = TLevel->liststart;
        while (Cand) {
            fprintf(outfile," \033[0;34m%d\033[0m",Cand->name);
            if (Cand->stnode && Cand->stnode->father) {
                fprintf(outfile," (%d)",Cand->stnode->father->name % 10000000);
            } else {
                fprintf(outfile," (%d)",0);
            }
            Cand = Cand->next;
        }
        fprintf(outfile,"\n");
        TLevel = TLevel->next;
    }
    fprintf(outfile,"---------------\n");
    fprintf(outfile,"-- GARBLIST ---\n");
    Cand = GarbList;
    while (Cand) {
        fprintf(outfile," \033[0;34m%d\033[0m",Cand->name);
        if (Cand->stnode && Cand->stnode->father) {
            fprintf(outfile," (%d)",Cand->stnode->father->name % 10000000);
        } else {
            fprintf(outfile," (%d)",0);
        }
        Cand = Cand->next;
    }
    fprintf(outfile,"\n");
    fprintf(outfile,"---------------\n");
}

void Place(int vtx, Candidate *Cand, Partition *Part, boolean update_part) {
    int vtxto, vtxpos;
    
    vtxpos = Cand->invlab[vtx];
    vtxto = CanonIndices[Part->inv[vtxpos]]++;
    if (Cand->lab[vtxpos] != Cand->lab[vtxto]) {
        Cand->lab[vtxpos] = Cand->lab[vtxto];
        Cand->lab[vtxto] = vtx;
        Cand->invlab[Cand->lab[vtxpos]] = vtxpos;
        Cand->invlab[Cand->lab[vtxto]] = vtxto;
    }
    if (update_part) {
        if (Part->cls[vtxto] > 1) {
            Part->cls[vtxto+1] = Part->cls[vtxto]-1;
            Part->cls[vtxto] = 1;
        }
    }
}

int Prefix_Cand(Candidate *Cand, int k) {
    int i = 0;
    
    while (i<k) {
        if (RefCand[i].vtx != Cand->lab[RefCand[i].pos]) {
            break;
        }
        i++;
    }
    return i;
}

TracesLevels* Prefix_Fix(Candidate *Cand1, int *Fix, int k) {
    int i;
    TracesLevels *Lev;
    
    Lev = FirstLevel;
    for (i=0; i<k; i++) {
        if (!Lev || (Cand1->lab[Lev->tgtpos] != Fix[i])) {
            break;
        }
        Lev = Lev->next;
    }
    return Lev->prev;
}

int Preprocess(sparsegraph *sg,
               permnode **ring,
               Candidate *Cand,
               int n,
               Partition *Part) {
    
    int i, j, j0, k, curr_cell, ind, ind0, ind1, ind2;
    int *sge;
    int HitClsInd, labi, nghb, value, SplInd, SplCntInd, sc, iend, CStackInd, newcell, TraceInd;
    
    VERB_PRINT("TPP",3,FALSE)
    CStackInd = 0;
    for (i = 0; i < n; i += Part->cls[i]) {
        if (TheGraph[Cand->lab[i]].d == 1) {
            CStack[CStackInd++] = i;
        }
    }
    
    TraceInd = Part->cells;
    
    if (CStackInd > 0) {
        ind = 0;
        while (ind < CStackInd) {
            SET2MARKS(Markers, MarkHitVtx, tv.mark)
            
            curr_cell = CStack[ind++];
            ind2 = curr_cell+Part->cls[curr_cell];
            HitClsInd = 0;
            for (i = curr_cell; i < ind2; i++) {
                labi = Cand->lab[i];
                nghb = *(TheGraph[labi].e);
                
                if (TheGraph[nghb].d != 1) {
                    TheGraph[labi].d = -1;
                    TheGraph[labi].one = TRUE;
                }
                
                if (MarkHitVtx[nghb] == tv.mark) {
                    NghCounts[nghb]++;
                }
                else {
                    value = Part->inv[Cand->invlab[nghb]];
                    MarkHitVtx[nghb] = tv.mark;
                    NghCounts[nghb] = 1;
                    if (Markers[value] != tv.mark) {
                        HitCls[HitClsInd++] = value;
                        Markers[value] = tv.mark;
                        HitVtx[value] = nghb;
                        ElmHitCll[value] = 1;
                    }
                    else {
                        HitVtx[value+ElmHitCll[value]++] = nghb;
                    }
                }
            }
            tv.mark++;
            
            sortints(HitCls,HitClsInd);
            SplInd = 0;
            SplCls[0] = n;
            for (j = 0; j < HitClsInd; j++) {
                ind1 = HitCls[j];
                if ((ElmHitCll[ind1] > 0) && (ElmHitCll[ind1] < Part->cls[ind1])) {
                    SplCls[SplInd++] = ind1;
                }
                else {
                    ind2 = ind1+Part->cls[ind1];
                    value = NghCounts[Cand->lab[ind1++]];
                    for (i = ind1; i < ind2; i++) {
                        if (NghCounts[Cand->lab[i]] != value) {
                            SplCls[SplInd++] = HitCls[j];
                            break;
                        }
                    }
                    if (i == ind2) {
                        ind1 = HitCls[j];
                        if (TheGraph[Cand->lab[ind1]].d != 1) {
                            for (i = ind1; i < ind2; i++) {
                                value = Cand->lab[i];
                                Edge_Delete(value, NghCounts[value], Cand);
                                sge = TheGraph[value].e+TheGraph[value].d;
                                if (NghCounts[value]>1) {
                                    factorial(&(tv.stats->grpsize1), &(tv.stats->grpsize2), NghCounts[value]);
                                    if (tv.permInd) ResetAutom(tv.permInd, n);
                                    for (j0=0; j0<NghCounts[value]-1; j0++) {
                                        SETPAIRSAUTANDTREE_PREPROC(sge[j0], sge[j0+1])
                                    }
                                    SETPAIRSAUTANDTREE_PREPROC(sge[j0], sge[0])
                                    SPECIALGENERATORS
                                    if (NghCounts[value] > 2) {
                                        if (tv.permInd) ResetAutom(tv.permInd, n);
                                        SETPAIRSAUTANDTREE_PREPROC(sge[0], sge[1])
                                        if (ti.build_autom) {
                                            SETPAIRSAUT(sge[1], sge[0])
                                        }
                                        MakeTree(sge[1], sge[0], sg, n, FALSE);
                                        SPECIALGENERATORS
                                    }
                                }
                            }
                            if (TheGraph[Cand->lab[ind1]].d == 1) {
                                CStack[CStackInd++] = ind1;
                            }
                        }
                    }
                }
            }
            
            if (SplInd) {
                
                for (sc = 0; sc < SplInd; sc++) {    /* For each cell C to be split */
                    ind0 = SplCls[sc];
                    ind1 = ind0 + Part->cls[ind0];
                    SplCntInd = 0;
                    if (ElmHitCll[ind0] < Part->cls[ind0]) {
                        SplCnt[SplCntInd++] = 0;
                        SplPos[0] = Part->cls[ind0] - ElmHitCll[ind0];
                    }
                    
                    /* According to the numbers of neighbors of C into the current cell */
                    /* compute how many vertices in C will be placed into the same new cell */
                    iend = ind0 + ElmHitCll[ind0];
                    for (i = ind0; i < iend; i++) {
                        value = NghCounts[HitVtx[i]];
                        if (Markers[value] != tv.mark) {
                            Markers[value] = tv.mark;
                            SplCnt[SplCntInd++] = value;
                            SplPos[value] = 1;
                        }
                        else {
                            SplPos[value]++;
                        }
                    }
                    tv.mark++;
                    
                    /* Sort the values deriving from the previous step */
                    sortints(SplCnt, SplCntInd);
                    
                    Part->cells += SplCntInd-1;
                    
                    /* Split the cell C and update the information for sizes of new cells */
                    /* Put the new cells into the stack */
                    i = ind0;
                    
                    for (k = 0; k < SplCntInd; k++) {
                        value = SplPos[SplCnt[k]];
                        Part->cls[i] = value;
                        SplPos[SplCnt[k]] = i;
                        i += value;
                        if (i < ind1) {
                            TraceInd++;
                        }
                    }
                    
                    /* Permute elements of the cell C */
                    iend = ind0 + ElmHitCll[ind0];
                    
                    for (i = ind0; i < iend; i++) {
                        value = HitVtx[i];
                        Edge_Delete(value, NghCounts[value], Cand);
                        
                        sge = TheGraph[value].e+TheGraph[value].d;
                        if (NghCounts[value] > 1) {
                            factorial(&(tv.stats->grpsize1), &(tv.stats->grpsize2), NghCounts[value]);
                            
                            if (tv.permInd) ResetAutom(tv.permInd, n);
                            for (j0=0; j0<NghCounts[value]-1; j0++) {
                                SETPAIRSAUTANDTREE_PREPROC(sge[j0], sge[j0+1])
                            }
                            SETPAIRSAUTANDTREE_PREPROC(sge[j0], sge[0])
                            SPECIALGENERATORS
                            if (NghCounts[value] > 2) {
                                if (tv.permInd) ResetAutom(tv.permInd, n);
                                SETPAIRSAUTANDTREE_PREPROC(sge[0], sge[1])
                                if (ti.build_autom) {
                                    SETPAIRSAUT(sge[1], sge[0])
                                }
                                MakeTree(sge[1], sge[0], sg, n, FALSE);
                                SPECIALGENERATORS
                            }
                        }
                        
                        j = SplPos[NghCounts[value]]++;         /* where HitVtx[i] goes */
                        k = Cand->invlab[value];                /* where HitVtx[i] is in lab */
                        Cand->lab[k] = Cand->lab[j];
                        Cand->lab[j] = value;
                        Cand->invlab[value] = j;
                        Cand->invlab[Cand->lab[k]] = k;
                        NghCounts[value] = 0;
                    }
                    
                    /* Reconstruct the cell C and update the inverse partition */
                    newcell = ind1 - ElmHitCll[ind0];
                    i = newcell;
                    ind2 = newcell+Part->cls[newcell]-1;
                    do {
                        Part->inv[i] = newcell;
                        if (i == ind2) {
                            newcell = i+1;
                            if (newcell < n) ind2 = newcell+Part->cls[newcell]-1;
                        }
                    }
                    while (++i < ind1);
                    
                    for (i = ind0, k = 0; k < SplCntInd; i+=Part->cls[i], k++) {
                        if ((k > 0) || (SplCnt[0] > 0)) {
                            if (TheGraph[Cand->lab[i]].d == 1) {
                                CStack[CStackInd++] = i;
                            }
                        }
                        if (Part->cls[i] == 1) {
                            Cand->singcode = MASHCOMM(Cand->singcode, Cand->lab[i]);
                        }
                    }
                    
                }
            }
        }
        return 1;
    }
    else {
        return 0;
    }
}

void PrintPartition(int *v, int *cls, int n, int l, boolean cell, boolean print_numcells, boolean print_cells) {
    int i, j, k, cu, cells;
    
    k=0;
    cu=0;
    cells = 0;
    fprintf(outfile, "[ ");
    for (i=0; i<n; i+=cls[i]) {
        cells++;
        if ((cls[i]<=0) || i>=n) {
            printf("WRONG");
            if (cls[i]<=0) {
                fprintf(outfile,"cls[%d]=%d; ",i,cls[i]);
            } else {
                fprintf(outfile,"i: %d > %d; ",i,n);
            }
            break;
        }
        if (cell) {
            fprintf(outfile, "(%d) ", i);
            cu += log10(i)+2;
        }
        if (print_cells) {
            for (j=i; j<i+cls[i]; j++) {
                fprintf(outfile, "%d ", v[j]+l);
                cu += log10(v[j]+l);
            }
        } else {
            j = i+cls[i];
        }
        if ((i+cls[i])<n) {
            fprintf(outfile, "| ");
            cu += 2;
        }
    }
    if (print_numcells) {
        fprintf(outfile,"] (%d cells)\n",cells);
    } else {
        fprintf(outfile,"]\n");
    }
    return;
}

void RemoveFromLevel(int lev) {
    Candidate *L,*LL;
    
    VERB_PRINT("RFL",3,FALSE);
    
    L = NextLevel->liststart;
    while (L) {
        LL = CodeArray[L->code].codFST;
        if (LL) {
            if (LL->level == lev) {
                CodeArray[L->code].codFST = L->next_samecode;
                if (CodeArray[L->code].codFST == NULL) {
                    CodeArray[L->code].codEND = NULL;
                }
            } else if (CodeArray[L->code].codEND->level == lev) {
                while (LL->next_samecode) {
                    if (LL->next_samecode->level == lev) {
                        break;
                    }
                    LL = LL->next_samecode;
                }
                LL->next_samecode = NULL;
                CodeArray[L->code].codEND = LL;
            }
        }
        
        LL = CodeArray[CLEANUP_CODES(L->singcode)].sinFST;
        if (LL) {
            if (LL->level == lev) {
                CodeArray[CLEANUP_CODES(L->singcode)].sinFST = L->next_samesingcode;
                if (CodeArray[CLEANUP_CODES(L->singcode)].sinFST == NULL) {
                    CodeArray[CLEANUP_CODES(L->singcode)].sinEND = NULL;
                }
            } else if (CodeArray[CLEANUP_CODES(L->singcode)].sinEND->level == lev) {
                while (LL->next_samesingcode) {
                    if (LL->next_samesingcode->level == lev) {
                        break;
                    }
                    LL = LL->next_samesingcode;
                }
                LL->next_samesingcode = NULL;
                CodeArray[CLEANUP_CODES(L->singcode)].sinEND = LL;
            }
        }
        
        L = L->next;
    }
    if (NextLevel->listend) {
        (NextLevel->listend)->next = GarbList;
        GarbList = NextLevel->liststart;
        NextLevel->liststart = NextLevel->listend = NULL;
    }
    NextLevel->listcounter = 0;
}

searchtrie *searchtrie_make(int name, int vertex, int level,
                            struct searchtrie *father, int n) {
    
    searchtrie *st;
    
    VERB_PRINT("STM",3,FALSE);
    
    if (tv.strienext == n) {
        tv.strienext = 0;
        tv.strielist->next = malloc(sizeof(struct trielist));
        if (tv.strielist->next == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
        tv.strielist->next->prev = tv.strielist;
        tv.strielist = tv.strielist->next;
        tv.strielist->next = NULL;
        tv.strielist->triearray = malloc(n*sizeof(searchtrie));
        if (tv.strielist->triearray == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
    }
    
    st = &(tv.strielist->triearray[tv.strienext]);
    st->father = father;
    st->name = name;
    st->index = tv.newindex+1;
    st->vtx = vertex;
    st->level = level;
    st->first_child = st->next_sibling = st->last_child = st->goes_to = NULL;
    if (st->father) {
        if (st->father->first_child) {
            st->father->last_child->next_sibling = st;
            st->father->last_child = st;
        }
        else {
            st->father->first_child = st->father->last_child = st;
        }
    }
    if (tv.newgotonode) {
        tv.newgotonode->goes_to = st;
        fprintf(outfile,"(A) \033[0;35m%d\033[0m->goes_to = %d\n",tv.newgotonode->name,st->name);
    }
    if (tv.gotonode) {
        st->goes_to = tv.gotonode;
        fprintf(outfile,"(B) \033[0;35m%d\033[0m->goes_to = %d\n",st->name,tv.gotonode->name);
        tv.gotonode = NULL;
    }
    tv.strienext++;
    return st;
}

trielist *searchtrie_new(int n) {
    VERB_PRINT("STNEW",3,FALSE)
    tv.strielist = malloc(sizeof(struct trielist));
    if (tv.strielist == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    tv.strielist->prev = tv.strielist->next = NULL;
    tv.strielist->triearray = malloc(n*sizeof(searchtrie));
    if (tv.strielist->triearray == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    tv.strielist->triearray[0].father = tv.strielist->triearray[0].first_child = NULL;
    tv.strielist->triearray[0].next_sibling = tv.strielist->triearray[0].last_child = NULL;
    tv.strielist->triearray[0].goes_to = NULL;
    tv.strielist->triearray[0].index = 1;
    tv.strielist->triearray[0].name = tv.strielist->triearray[0].level = 0;
    tv.strielist->triearray[0].vtx = n;
    tv.strienext = 1;
    return tv.strielist;
}

void Select_from_CStack(int *cls, int CStackInd, int CStackEnd) {
    int i, j, pos, size, minsize, end;
    
    minsize = NAUTY_INFINITY;
    pos = i = CStackInd;
    end = CStackInd - 100;
    while (i > CStackEnd) {
        size = cls[CStack[i]];
        if (size < minsize) {
            pos = i;
            minsize = size;
        }
        if ((size <= 40) || (i < end)) {
            break;
        }
        i--;
    }
    j = CStack[pos];
    CStack[pos] = CStack[CStackInd];
    CStack[CStackInd] = j;
    return;
}

boolean Check_whole_group(int n) {
    int i, j, val;
    Candidate *FirstCand;
    boolean orbitcell;
    
    if ((tv.group_lev < tv.to_lev) && !ti.first_matching && ti.thegrouphaschanged) {
        
        FirstCand = Levels[tv.to_lev]->liststart;
        val = tv.orbits[FirstCand->lab[FirstLevel->tgtcell]];
        for (i=FirstLevel->tgtcell; i<FirstLevel->tgtend; i++) {
            if (tv.orbits[FirstCand->lab[i]] != val) {
                break;
            }
        }
        if (i<FirstLevel->tgtend) {
            orbitcell = FALSE;
        } else {
            orbitcell = TRUE;
        }
        if (orbitcell) {
            FirstCand = Levels[tv.to_lev]->liststart;
            FixBase(fix, FirstCand, 0, tv.firstpath_lev);  // non c'è più tv.firstpath_lev, correggere quando viene reintrodotta qs funzione
            VERB_TIME_MINUS(2,tvc.schreier1);
            VERB_PRINT("GOM2b",3,FALSE)
            getorbitsmin(fix, tv.nfix, gpB, &gensB, &tv.currorbit, NULL, n, n, TRUE);
            VERB_TIME_PLUS(2,tvc.schreier1);
            for (j=2; j<=tv.firstpath_lev; j++) {
                tv.currorbit = findcurrorbits(gpB, j-1);
                val = tv.currorbit[FirstCand->lab[Levels[j]->tgtcell]];
                for (i=Levels[j]->tgtcell; i<Levels[j]->tgtend; i++) {
                    if (tv.currorbit[FirstCand->lab[i]] != val) {
                        break;
                    }
                }
                if (i<Levels[j]->tgtend) {
                    break;
                }
            }
            tv.group_lev = j-1;
            if (tv.group_lev >= tv.to_lev) {
                ti.thegrouphaschanged = FALSE;
            }
        }
        /* End check the whole group */
    }
    return TRUE;
}

void ResetAutom(int q, int n) {
    int i;
    
    if (n/q < 256) {
        memcpy(AUTPERM, IDENTITY_PERM, n*sizeof(int));
    }
    else {
        for (i=0; i<q; i++) {
            AUTPERM[PrmPairs[i].arg] = PrmPairs[i].arg;
        }
    }
    tv.permInd = 0;
    return;
}

void Sort_target_cell(Candidate *Cand) {
    int i;
    sortints(Cand->lab+NextLevel->tgtcell, NextLevel->tgtsize);
    for (i=NextLevel->tgtcell; i<NextLevel->tgtend; i++) {
        Cand->invlab[Cand->lab[i]] = i;
    }
    Cand->sortedlab = TRUE;
    return;
}

int spinelementorbsize(int *orbits, int *lab, int size, int elem) {
    int i, j, val;
    
    j = 0;
    val = orbits[elem];
    for (i = 0; i < size; ++i) {
        if (orbits[lab[i]] == val) ++j;
    }
    return j;
}

boolean TargetCell(sparsegraph *g_arg, Candidate *TargCand, Partition *Part, int n, int m, TracesLevels *Level) {
    int i, vtx, vtx_d, Lev, Lv;
    int TCell, TCSize, loopstart, loopend;
    int loop1, loop2, loop3, lastsize;
    boolean divided;
    TracesLevels *AuxLevel;
    
    VERB_PRINT("TCNEW",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }
    
    AuxLevel = Level;
    Lv = Level->level;
    Lev = Lv+1;
    TCell = -1;
    //    TCSize = n+1;    /* choose the smallest */
    TCSize = 1;
    
    if (tv.compstage == 2) {
        loopstart = Level->tgtcell;
    } else {
        loopstart = Part->inv[Level->tgtcell];
    }
    loopend = Level->tgtend;
    divided = FALSE;
    lastsize = 0;
    while (TCell < 0) {
        i = loopstart;
        while (i < loopend) {
            //            if ((Part->cls[i] > 1) && (Part->cls[i] < TCSize)) {   /* choose the smallest */
            if (Part->cls[i] > TCSize) {
                vtx = TargCand->lab[i];
                vtx_d = TheGraph[vtx].d;
                if (tv.options->weighted) {
                    TCSize = Part->cls[i];
                    TCell = i;
                    if (TCSize == lastsize) break;
                } else {
                    if (vtx_d > 2) {
                        if (NonSingDeg(vtx, TargCand, Part) > 2) {
                            TCSize = Part->cls[i];
                            TCell = i;
                            if (TCSize == lastsize) break;
                        }
                    }
                }
            }
            i += Part->cls[i];
            if (i==loopend) {
                if (divided) {
                    loopstart = loop1;
                    loopend = loop2;
                    i = loopstart;
                    divided = FALSE;
                }
            }
        }
        if (TCell < 0) {
            if (Lv == 0) {
                return FALSE;
            } else {
                lastsize = AuxLevel->tgtsize;
                loop2 = AuxLevel->tgtend;
                AuxLevel = AuxLevel->tgtfrom;
                Lv = AuxLevel->level;
                loop1 = AuxLevel->tgtcell;
                loop3 = AuxLevel->tgtend;
                if (loop2 < loop3) {
                    loopstart = Part->inv[loop2];
                    loopend = loop3;
                    divided = TRUE;
                    
                } else {
                    loopstart = Part->inv[loop1];
                    loopend = loop2;
                    divided = FALSE;
                }
            }
        }
    }
    if (!Level->next) Level->next = NewLevel(Level,Lev,n);
    Level = Level->next;
    Level->tgtfrom = AuxLevel;
    Level->tgtcell = TCell;
    Level->tgtsize = TCSize;
    Level->tgtend = Level->tgtcell + TCSize;
    Level->tgtpos = Level->tgtend - 1;
    TCellLevel = Level;
    
    if (Lv != Lev) {  // Lev-1??
        BreakSteps[Lev] = ++tv.brkstpcount;
    }
    return TRUE;
}

boolean TargetCell_Ngh(sparsegraph *g_arg, Candidate *TargCand, Partition *Part, int n, int m, TracesLevels *Level) {
    int i, vtx, vtx_d, Lev, Lv;
    int TCell, TCSize, loopstart, loopend;
    int loop1, loop2, loop3, lastsize;
    boolean divided;
    TracesLevels *AuxLevel;
    int *nghb;
    int curlen = 0;
    
    VERB_PRINT("TCNGH",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }
    
    //    fprintf(outfile, "tv.cell_ngh: %d; ", tv.cell_ngh);
    AuxLevel = Level;
    Lv = Level->level;
    Lev = Lv+1;
    TCell = -1;
    TCSize = 1;
    
    if (tv.cell_ngh != -1) {
        if (nextelement(active_nghs,m,-1) < 0) {
            //            PrintPartition(TargCand->lab, Part->cls, n, labelorg, TRUE, TRUE, TRUE);
            vtx = TargCand->lab[tv.cell_ngh];
            //            fprintf(outfile,"\033[31;1mVTX:%d; \033[0m",vtx);
            vtx_d = TheGraph[vtx].d;
            nghb =  TheGraph[vtx].e;
            for (i=0; i<vtx_d; i++) {
                //                fprintf(outfile,"\033[32;1mN:%d \033[0m",nghb[i]);
                ADDELEMENT(active_nghs,Part->inv[TargCand->invlab[nghb[i]]]);
                //                fprintf(outfile,"\033[33;1m(%d) \033[0m", Part->inv[TargCand->invlab[nghb[i]]]);
            }
        }
        tv.cell_ngh = -1;
    }
    
    if (nextelement(active_nghs,m,-1) != -1) {
        for (i = -1; (i = nextelement(active_nghs,m,i)) >= 0;) {
            //            fprintf(outfile,"\033[34;1m[%d] \033[0m",i);
            if (Part->cls[i] > 1) {
                TCell = i;
                TCSize = Part->cls[i];
                DELELEMENT(active_nghs,i);
                break;
            } else {
                DELELEMENT(active_nghs,i);
            }
        }
    }
    
    if (TCell < 0) {
        if (tv.compstage == 2) {
            loopstart = Level->tgtcell;
        } else {
            loopstart = Part->inv[Level->tgtcell];
        }
        loopend = Level->tgtend;
        divided = FALSE;
        lastsize = 0;
        while (TCell < 0) {
            i = loopstart;
            while (i < loopend) {
                if (Part->cls[i] > TCSize) {
                    vtx = TargCand->lab[i];
                    vtx_d = TheGraph[vtx].d;
                    if (tv.options->weighted) {
                        TCSize = Part->cls[i];
                        TCell = i;
                        if (TCSize == lastsize) break;
                    } else {
                        if (vtx_d > 2) {
                            if (NonSingDeg(vtx, TargCand, Part) > 2) {
                                TCSize = Part->cls[i];
                                TCell = i;
                                if (TCSize == lastsize) break;
                            }
                        }
                    }
                }
                i += Part->cls[i];
                if (i==loopend) {
                    if (divided) {
                        loopstart = loop1;
                        loopend = loop2;
                        i = loopstart;
                        divided = FALSE;
                    }
                }
            }
            if (TCell < 0) {
                if (Lv == 0) {
                    return FALSE;
                } else {
                    lastsize = AuxLevel->tgtsize;
                    loop2 = AuxLevel->tgtend;
                    AuxLevel = AuxLevel->tgtfrom;
                    Lv = AuxLevel->level;
                    loop1 = AuxLevel->tgtcell;
                    loop3 = AuxLevel->tgtend;
                    if (loop2 < loop3) {
                        loopstart = Part->inv[loop2];
                        loopend = loop3;
                        divided = TRUE;
                        
                    } else {
                        loopstart = Part->inv[loop1];
                        loopend = loop2;
                        divided = FALSE;
                    }
                }
            }
        }
        tv.cell_ngh = TCell+TCSize-1;
        //        fprintf(outfile,"\033[35;1mTCELL:%d \033[0m",tv.cell_ngh);
    }
    
    //    if (nextelement(active_nghs,m,-1) < 0) {
    //        PrintPartition(TargCand->lab, Part->cls, n, labelorg, TRUE, TRUE, TRUE);
    //        vtx = TargCand->lab[TCell];
    //        fprintf(outfile,"VTX %d; ",vtx);
    //        vtx_d = TheGraph[vtx].d;
    //        nghb =  TheGraph[vtx].e;
    //        for (i=0; i<vtx_d; i++) {
    //            fprintf(outfile,"N%d ",nghb[i]);
    //            ADDELEMENT(active_nghs,Part->inv[TargCand->invlab[nghb[i]]]);
    //            fprintf(outfile," (%d)", Part->inv[TargCand->invlab[nghb[i]]]);
    //        }
    //    }
    //
    
    if (!Level->next) Level->next = NewLevel(Level,Lev,n);
    Level = Level->next;
    Level->tgtfrom = AuxLevel;
    Level->tgtcell = TCell;
    Level->tgtsize = TCSize;
    Level->tgtend = Level->tgtcell + TCSize;
    Level->tgtpos = Level->tgtend - 1;
    TCellLevel = Level;
    
    if (Lv != Lev) {  // Lev-1??
        BreakSteps[Lev] = ++tv.brkstpcount;
    }
    
    return TRUE;
}

boolean TargetCell_WL2(sparsegraph *g_arg, Candidate *TargCand, Partition *Part, int n, int m, TracesLevels *Level) {
    int i,j;
    int vtx, vtx_d;
    int Lev, Lv;
    int maxcells;
    int TCell, TCSize;
    Candidate *ThisCand;
    Partition *ThisPart;
    TracesLevels *AuxLevel;
    
    VERB_PRINT("TCWL2",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }
    
    ThisPart = NewPartition(n);
    ThisCand = NewCandidate(n, &GarbList, TRUE);
    
    AuxLevel = Level;
    Lv = Level->level;
    Lev = Lv+1;
    TCell = -1;
    TCSize = 1;
    maxcells = 0;
    
    for (i=0; i<n; i+=Part->cls[i]) {
        for (j=i; j<i+Part->cls[i]; j++) {
            
            VERBOSITY(2) {fprintf(outfile,"%5d @ lev %d\r",j+labelorg,Level->level);}
            
            vtx = TargCand->lab[j];
            vtx_d = TheGraph[vtx].d;
            if ((Part->cls[i] > 1) && vtx_d && (NonSingDeg(vtx, TargCand, Part) > 2)) {
                CopyCand(ThisCand, TargCand, n, NULL, NULL);
                CopyPart(ThisPart, Part, n);
                
                /*     Individualization & Refinement   */
                Individualize(ThisPart, ThisCand, TargCand->lab[j], i,0);
                tv.options->defaultptn = FALSE;
                
                Traces_refine(ThisCand,
                              ThisPart,
                              n,
                              n, /* int targetcell (n=notargetcell) */
                              0, /* int num_indv */
                              1, /* int startcode */
                              7,  /* int make_code */
                              FALSE, /* boolean trc */
                              FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                              FALSE  /* boolean sng */
                              );
                
                if (ThisPart->cells > maxcells) {
                    maxcells = ThisPart->cells;
                    TCell=i;
                    TCSize=Part->cls[i];
                }
            }
            if (!tv.options->getcanon) {
                break;
            }
        }
    }
    
    Free_Cand(ThisCand);
    Free_Part(ThisPart);
    
    if (TCell < 0) {
        return FALSE;
    }
    
    if (!Level->next) Level->next = NewLevel(Level,Lev,n);
    Level = Level->next;
    Level->tgtfrom = AuxLevel;
    Level->tgtcell = TCell;
    Level->tgtsize = TCSize;
    Level->tgtend = Level->tgtcell + TCSize;
    Level->tgtpos = Level->tgtend - 1;
    TCellLevel = Level;
    
    return TRUE;
}

boolean TargetCell_dv(sparsegraph *g_arg, Candidate *TargCand, Partition *Part, int n, int m, TracesLevels *Level) {
    int i,j;
    int vtx, vtx_d;
    int Lev, Lv;
    int maxcells;
    int TCell, TCSize;
    Candidate *ThisCand;
    Partition *ThisPart;
    TracesLevels *AuxLevel;
    
    VERB_PRINT("TCWL2",3,FALSE)
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }
    
    ThisPart = NewPartition(n);
    ThisCand = NewCandidate(n, &GarbList, TRUE);
    
    AuxLevel = Level;
    Lv = Level->level;
    Lev = Lv+1;
    TCell = -1;
    TCSize = 1;
    maxcells = 0;
    
    for (i=0; i<n; i+=Part->cls[i]) {
        for (j=i; j<i+Part->cls[i]; j++) {
            
            VERBOSITY(2) {fprintf(outfile,"%5d @ lev %d\r",j+labelorg,Level->level);}
            
            vtx = TargCand->lab[j];
            vtx_d = TheGraph[vtx].d;
            if ((Part->cls[i] > 1) && vtx_d && (NonSingDeg(vtx, TargCand, Part) > 2)) {
                CopyCand(ThisCand, TargCand, n, NULL, NULL);
                CopyPart(ThisPart, Part, n);
                
                /*     Individualization & Refinement   */
                Individualize(ThisPart, ThisCand, TargCand->lab[j], i,0);
                tv.options->defaultptn = FALSE;
                
                Traces_refine(ThisCand,
                              ThisPart,
                              n,
                              n, /* int targetcell (n=notargetcell) */
                              0, /* int num_indv */
                              1, /* int startcode */
                              7,  /* int make_code */
                              FALSE, /* boolean trc */
                              FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                              FALSE  /* boolean sng */
                              );
                
                if (ThisPart->cells > maxcells) {
                    maxcells = ThisPart->cells;
                    TCell=i;
                    TCSize=Part->cls[i];
                }
            }
            if (!tv.options->getcanon) {
                break;
            }
        }
    }
    
    Free_Cand(ThisCand);
    Free_Part(ThisPart);
    
    if (TCell < 0) {
        return FALSE;
    }
    
    if (!Level->next) Level->next = NewLevel(Level,Lev,n);
    Level = Level->next;
    Level->tgtfrom = AuxLevel;
    Level->tgtcell = TCell;
    Level->tgtsize = TCSize;
    Level->tgtend = Level->tgtcell + TCSize;
    Level->tgtpos = Level->tgtend - 1;
    TCellLevel = Level;
    
    return TRUE;
}

boolean TargetCell_WL2_Plus(sparsegraph *g_arg, Candidate *TargCand, Partition *Part, int n, int m, TracesLevels *Level) {
    int i,j,k;
    int vtx, vtx_d;
    int Lev, Lv;
    int maxcells;
    int TCell, TCSize;
    Candidate *ThisCand, *FirstCand, *WhichCand;
    Partition *ThisPart, *FirstPart, *WhichPart;
    TracesLevels *AuxLevel;
    
    VERB_PRINT("TCWL2P",3,FALSE)
    
    if ((Part->cells == n) || (!tv.options->weighted && (tv.maxdeg <=2))) {
        return FALSE;
    }
    
    ThisPart = NewPartition(n);
    ThisCand = NewCandidate(n, &GarbList, TRUE);
    FirstPart = NewPartition(n);
    FirstCand = NewCandidate(n, &GarbList, TRUE);
    
    AuxLevel = Level;
    Lv = Level->level;
    Lev = Lv+1;
    TCell = -1;
    TCSize = 1;
    maxcells = 0;
    
    for (i=0; i<n; i+=Part->cls[i]) {
        for (j=i; j<i+Part->cls[i]; j++) {
            VERBOSITY(2) {fprintf(outfile,"%5d\r",j+labelorg);}
            vtx = TargCand->lab[j];
            vtx_d = TheGraph[vtx].d;
            if ((Part->cls[i] > 1) && vtx_d) {
                if (i == j) {
                    WhichCand = FirstCand;
                    WhichPart = FirstPart;
                } else {
                    WhichCand = ThisCand;
                    WhichPart = ThisPart;
                }
                
                CopyCand(WhichCand, TargCand, n, NULL, NULL);
                CopyPart(WhichPart, Part, n);
                Individualize(WhichPart, WhichCand, TargCand->lab[j], i,0);
                tv.options->defaultptn = FALSE;
                
                /*     QUI RAFFINEMENTO   */
                Traces_refine(WhichCand,
                              WhichPart,
                              n,
                              n, /* int targetcell (n=notargetcell) */
                              0, /* int num_indv */
                              1, /* int startcode */
                              7,  /* int make_code */
                              FALSE, /* boolean trc */
                              FALSE, /* int mrf (FALSE, 1 random indiv, 2 repeat indiv, 3 indexed indiv */
                              FALSE  /* boolean sng */
                              );
                
                if (WhichPart->cells > maxcells) {
                    maxcells = WhichPart->cells;
                    TCell=i;
                    TCSize=Part->cls[i];
                }
                
                if (i != j) {
                    for (k=0; k<n; k+=ThisPart->cls[k]) {
                        if (ThisPart->cls[k] == 1) {
                            if (FirstPart->cls[FirstPart->inv[FirstCand->invlab[ThisCand->lab[k]]]] != 1) {
                                break;
                            }
                        } else  {
                            if (k != FirstPart->inv[FirstCand->invlab[ThisCand->lab[k]]]) {
                                break;
                            }
                        }
                    }
                    if (k == n) {
                        TCell=i;
                        TCSize=Part->cls[i];
                        i = n;
                        break;
                    }
                }
            }
        }
    }
    
    Free_Cand(FirstCand);
    Free_Part(FirstPart);
    Free_Cand(ThisCand);
    Free_Part(ThisPart);
    
    if (TCell < 0) {
        return FALSE;
    }
    
    if (!Level->next) Level->next = NewLevel(Level,Lev,n);
    Level = Level->next;
    Level->tgtfrom = AuxLevel;
    Level->tgtcell = TCell;
    Level->tgtsize = TCSize;
    Level->tgtend = Level->tgtcell + TCSize;
    Level->tgtpos = Level->tgtend - 1;
    TCellLevel = Level;
    
    return TRUE;
}


void traces_freedyn(void) {
    /* Free the static dynamic memory used by Traces */
    int i;
    
    if (tv.compstage) {
        for (i=0; i<RefCand_sz-1; i++) {
            free(RefCand[i].orbs);
        }
    }
    
    i = 0;
    while (TrieArray[i]) {
        free(TrieArray[i++]);
    }
    
#if !MAXN
    DYNFREE(BreakSteps, BreakSteps_sz);
    DYNFREE(CStack, CStack_sz);
    DYNFREE(CurrOrbSize, CurrOrbSize_sz);
    DYNFREE(Diff, Diff_sz);
    DYNFREE(fix, fix_sz);
    DYNFREE(MultRefCells, MultRefCells_sz);
    DYNFREE(OrbSize, OrbSize_sz);
    DYNFREE(TempOrbList, TempOrbList_sz);
    DYNFREE(RefCells, RefCells_sz);
    DYNFREE(RefPath, RefPath_sz);
    DYNFREE(RefCand, RefCand_sz);
    DYNFREE(SplCls, SplCls_sz);
    DYNFREE(SplCnt, SplCnt_sz);
    DYNFREE(SplPos, SplPos_sz);
    DYNFREE(TheLongTrace, TheLongTrace_sz);
    DYNFREE(TEMPLAB, TEMPLAB_sz);
    DYNFREE(TEMPINVLAB, TEMPINVLAB_sz);
    DYNFREE(WeightsSeq, WeightsSeq_sz);
    DYNFREE(CodeArray, CodeArray_sz);
    DYNFREE(WorkArray0, WorkArray0_sz);
    DYNFREE(WorkArray6, WorkArray6_sz);
    DYNFREE(WorkArray7, WorkArray7_sz);
    DYNFREE(Neighbs1, Neighbs1_sz);
    DYNFREE(Neighbs2, Neighbs2_sz);
    DYNFREE(Levels, Levels_sz);
    DYNFREE(TrieArray, TrieArray_sz);
#endif
}

void traces_grouporder_freedyn(void) {
    /* Free the static dynamic memory used by Traces */
#if !MAXN
    DYNFREE(AUTPERM, AUTPERM_sz);
    DYNFREE(Factorials, Factorials_sz);
    DYNFREE(IDENTITY_PERM, IDENTITY_PERM_sz);
    DYNFREE(Markers, Markers_sz);
    DYNFREE(TreeMarkers, TreeMarkers_sz);
    DYNFREE(AutMarkers, AutMarkers_sz);
    DYNFREE(MarkHitVtx, MarkHitVtx_sz);
    DYNFREE(NghCounts, NghCounts_sz);
    DYNFREE(OrbList, OrbList_sz);
    DYNFREE(PrmPairs, PrmPairs_sz);
    DYNFREE(Singletons, Singletons_sz);
    DYNFREE(StackMarkers, StackMarkers_sz);
    DYNFREE(Work_Array, Work_Array_sz);
    DYNFREE(WorkArray1, WorkArray1_sz);
    DYNFREE(WorkArray2, WorkArray2_sz);
    DYNFREE(WorkArray3, WorkArray3_sz);
    DYNFREE(WorkArray4, WorkArray4_sz);
    DYNFREE(WorkArray5, WorkArray5_sz);
    DYNFREE(TreeStack, TreeStack_sz);
    DYNFREE(TheGraph, TheGraph_sz);
#endif
}

boolean TreeFyTwo(int From, Candidate *Cand1, Candidate *Cand2, Partition *Part, int n) {
    int i, i1, i2, j1, j2, k;
    int vtx1, vtx2, ngh1, ngh2, arg, val;
    int *tgtc1, *tgtc2, *adj1, *adj2;
    int iend;
    
    SETMARK(Markers, tv.mark)
    
    i2=0;
    
    if (tv.permInd) ResetAutom(tv.permInd, n);
    i1 = Levels[From]->tgtsize;
    tgtc1 = Cand1->lab+Levels[From]->tgtcell;
    tgtc2 = Cand2->lab+Levels[From]->tgtcell;
    for (i=0; i<i1; i++) {
        arg = tgtc1[i];
        val = tgtc2[i];
        if ((Markers[arg] != tv.mark) && (Markers[val] != tv.mark)) {
            SETPAIRSAUT(arg, val)
            SETPAIRSAUT(val, arg)
            Markers[arg] = tv.mark;
            Markers[val] = tv.mark;
        } else {
            return FALSE;    /*  160715  */
        }
    }
    
    while (i2 < tv.permInd) {
        vtx1 = PrmPairs[i2].arg;
        vtx2 = PrmPairs[i2++].val;
        adj1 = TheGraph[vtx1].e;
        adj2 = TheGraph[vtx2].e;
        iend = TheGraph[vtx1].d;
        j1 = j2 = 0;
        for (k=0; k < iend; k++) {
            ngh1 = adj1[k];
            if (Markers[ngh1] != tv.mark) {
                Neighbs1[j1++] = Cand1->invlab[ngh1];
            }
            ngh2 = adj2[k];
            if (Markers[ngh2] != tv.mark) {
                Neighbs2[j2++] = Cand2->invlab[ngh2];
            }
        }
        
        k = tv.permInd;
        if (j1 == j2) {
            sortints(Neighbs1, j1);
            sortints(Neighbs2, j2);
            for (i=0; i<j1; i++) {
                arg = Cand1->lab[Neighbs1[i]];
                val = Cand2->lab[Neighbs2[i]];
                if ((Markers[arg] != tv.mark) && (Markers[val] != tv.mark)) {
                    SETPAIRSAUT(arg, val)
                    SETPAIRSAUT(val, arg)
                    Markers[arg] = tv.mark;
                    Markers[val] = tv.mark;
                }
            }
        }
    }
    return TRUE;
}

/*****************************************************************************
 *                                                                            *
 *  trie_class(t,c) classifies vertices according to weights of their edges   *
 *                                                                            *
 *****************************************************************************/

void  trie_class(trie *t, int *count) {
    if (t->first_child == NULL) {
        WeightsSeq[t->value] = *count;
        if (t->next_sibling == NULL) (*count)++;
        return;
    }
    else {
        t = t->first_child;
        while (t) {
            trie_class(t,count);
            t = t->next_sibling;
        }
    }
}

int trie_classify(int n) {
    
    int i, j, ord;
    int *ngh1, *wgh1;
    fprintf(outfile, "Trie_newB\n");
    
    trieroot = trie_new(n);
    ord = 0;
    
    for (i=0; i<n; i++) {
        ngh1 = TheGraph[i].e;
        wgh1 = TheGraph[i].w;
        sort2ints(wgh1, ngh1, TheGraph[i].d);
        
        trieref = trieroot;
        for (j=0; j<TheGraph[i].d; j++) {
            trieref = trie_make(trieref, wgh1[j], n);
        }
        trieref = trie_make(trieref, n, n);
        trie_make(trieref, i, n);
    }
    trie_class(trieroot,&ord);
    
    for (i=0; i<=tv.triepos; i++) {
        free(TrieArray[i]);
    }
    trieroot = NULL;
    return ord-1;
}

struct trie *trie_comp(trie *t, int value) {
    VERB_PRINT("Trie_cmp",3,FALSE)
    
    if (t->first_child) {
        t = t->first_child;
        while (t) {
            if  (value != t->value) {
                t = t->next_sibling;
            }
            else {
                break;
            }
        }
        return t;
    }
    else {
        return NULL;
    }
}

/*****************************************************************************
 *                                                                            *
 *  trie_make(t,v,n,tv) places the value v into the trie t                    *
 *                                                                            *
 *****************************************************************************/

struct trie *trie_make(trie *t, int value, int n) {
    trie *t1;
    VERB_PRINT("Trie_mk",3,FALSE)
    
    t1 = t;
    if (tv.trienext == n) {
        tv.trienext = 0;
        tv.triepos++;
        TrieArray[tv.triepos] = malloc(n*sizeof(trie));
        if (TrieArray[tv.triepos] == NULL) {
            fprintf(ERRFILE, "\nError, memory not allocated.\n");
            exit(1);
        }
    }
    if (t->first_child) {
        t = t->first_child;
        if (value < t->value) {
            t1->first_child = &TrieArray[tv.triepos][tv.trienext++];
            t1->first_child->next_sibling = t;
            t1->first_child->first_child = NULL;
            t = t1->first_child;
            t->value = value;
            return t;
        }
        while (value > t->value) {
            t1 = t;
            if (t->next_sibling) {
                t = t->next_sibling;
            }
            else break;
        }
        if (value == t->value) {
            return t;
        }
        t1->next_sibling = &TrieArray[tv.triepos][tv.trienext++];
        t1->next_sibling->first_child = t1->next_sibling->next_sibling = NULL;
        if (t != t1) {
            t1->next_sibling->next_sibling = t;
        }
        t = t1->next_sibling;
    }
    else {
        t->first_child = &TrieArray[tv.triepos][tv.trienext++];
        t = t->first_child;
        t->first_child = t->next_sibling = NULL;
    }
    t->value = value;
    return t;
}

struct trie *trie_new(int n) {
    
    TrieArray[0] = malloc(n*sizeof(trie));
    if (TrieArray[0] == NULL) {
        fprintf(ERRFILE, "\nError, memory not allocated.\n");
        exit(1);
    }
    TrieArray[0][0].first_child = TrieArray[0][0].next_sibling = NULL;
    tv.triepos = 0;
    tv.trienext = 1;
    return TrieArray[0];
}

/*********************************************************************************
 *                                                                                *
 *  WeightCodes(n,nde) transforms the weight w(u,v) of an edge into a new weight  *
 *  W(u,v) such that W(a,b) = W(c,d) iff w(a,b) = w(c,d) and w(b,a) = w(d,c).     *
 *                                                                                *
 *********************************************************************************/

void WeightCodes(int n, size_t nde) {
    int i,j,aux;
    size_t ord;
    int deg, vtx1, vtx2, *ngh1, *ngh2, *wgh1, *wgh2;
    
    DYNALLSTAT(int, VArray, VArray_sz);
    DYNALLSTAT(weightwhere, WArray, WArray_sz);
    DYNALLSTAT(grph_strct, TheAuxGraph, TheAuxGraph_sz);
    DYNALLOC1(int, VArray, VArray_sz, nde+n, "WeightCodes");
    DYNALLOC1(weightwhere, WArray, WArray_sz, nde+n, "WeightCodes");
    DYNALLOC1(grph_strct, TheAuxGraph, TheAuxGraph_sz, n, "WeightCodes");
    
    memcpy(TheAuxGraph,TheGraph,n*sizeof(grph_strct));
    
    ord = 0;
    for (vtx1=0; vtx1<n; vtx1++) {
        ngh1 = TheAuxGraph[vtx1].e;
        wgh1 = TheAuxGraph[vtx1].w;
        deg = TheAuxGraph[vtx1].d;
        for (i=0; i<deg; i++) {
            vtx2 = ngh1[i];
            ngh2 = (TheAuxGraph[vtx2].e)++;
            wgh2 = (TheAuxGraph[vtx2].w)++;
            (TheAuxGraph[vtx2].d)--;
            VArray[ord] = wgh1[i];
            WArray[ord].weight = *wgh2;
            WArray[ord++].ref = &(wgh1[i]);
            if (vtx1 != vtx2) {
                VArray[ord] = *wgh2;
                WArray[ord].weight = wgh1[i];
                WArray[ord++].ref = wgh2;
            }
        }
    }
    sortweights(VArray,WArray,ord);
    
    /* swap VArray and WArray.weight */
    for (i=0; i<nde; i++) {
        aux = VArray[i];
        VArray[i] = WArray[i].weight;
        WArray[i].weight = aux;
    }
    
    i = j = 0;
    do {
        if (WArray[i].weight == WArray[j].weight) {
            j++;
        } else {
            sortweights(VArray+i,WArray+i,j-i);
            i = j;
        }
    } while (j<nde);
    sortweights(VArray+i,WArray+i,j-i);
    
    /* weight class */
    ord = 0;
    *(WArray[0].ref) = 0;
    for (i=1; i<nde; i++) {
        if ((WArray[i].weight != WArray[i-1].weight) || (VArray[i] != VArray[i-1])) {
            ord++;
        }
        *(WArray[i].ref) = ord;
    }
    
    DYNFREE(VArray, VArray_sz);
    DYNFREE(WArray, WArray_sz);
    DYNFREE(TheAuxGraph, TheAuxGraph_sz);
}


/*   PRINTING FUNCTIONS */
void Print_Index(searchtrie *V, int w) {
    fprintf(outfile,"Set index @ %d: Name %d, index %d\n",w,V->name,V->index);
    return;
}

void Print_Level(TracesLevels Level, int Lev, int n) {
    
    VERB_PRINT("PrLev",3,FALSE)
    VERBOSITY(3) {
        Levels_dump(n, FALSE);
    }
    if (tv.compstage != 2) {
        if (color) {
            Print_Line(16+tv.digits+1, "=", FALSE);
            fprintf(outfile, " \033[30;1mLEVEL %d:\033[0m %d cell%s; %d singleton%s; %d orbit%s;",
                    Lev,
                    SS(Level.part->cells, "", "s"),
                    SS((Level.part->cells == n) ? n : Level.singend, "", "s"),
                    SS(tv.stats->numorbits, "", "s"));
        } else {
            Print_Line(16+tv.digits+1, "-", FALSE);
            fprintf(outfile, " LEVEL %d: %d cell%s; %d singleton%s; %d orbit%s;",
                    Lev,
                    SS(Level.part->cells, "", "s"),
                    SS((Level.part->cells == n) ? n : Level.singend, "", "s"),
                    SS(tv.stats->numorbits, "", "s"));
        }
        if (Lev) {
            fprintf(outfile, " target cell size: %d; %lu node%s (%lu kept); %d update%s;",
                    Level.tgtsize,
                    SS(Level.levelcounter, "", "s"),
                    Level.keptcounter,
                    SS(Level.updates, "", "s"));
            if (Lev <= tv.group_lev) fprintf(outfile, " group_level: %d;", tv.group_lev);
        }
    } else {
        if (color) {
            Print_Line(16+tv.digits+1, "=", FALSE);
            fprintf(outfile, " \033[30;1mLEVEL %d -> %d:\033[0m %d -> %d cell%s; %d orbit%s;",
                    Lev, Lev+1,
                    Level.part->cells, SS(tv.finalnumcells, "", "s"),
                    SS(tv.stats->numorbits, "", "s"));
        } else {
            Print_Line(16+tv.digits+1, "-", FALSE);
            fprintf(outfile, " LEVEL %d -> %d: %d -> %d cell%s; %d orbit%s;",
                    Lev, Lev+1,
                    Level.part->cells, SS(tv.finalnumcells, "", "s"),
                    SS(tv.stats->numorbits, "", "s"));
        }
        if (Lev) {
            fprintf(outfile, " target cell size: %d; %lu node%s (%lu interrupted);",
                    Level.next->tgtsize,
                    SS(Level.next->levelcounter, "", "s"),
                    Level.next->keptcounter);
            if (Lev <= tv.group_lev) fprintf(outfile, " group_level: %d;", tv.group_lev);
        }
    }
    fprintf(outfile," cpu time = %.6f seconds",(clock()-start_time) / CLOCKS_PER_SEC);
    fprintf(outfile, "\n");
}

void Print_Line(int K, char *c, boolean cr) {
    int tmp;
    
    for (tmp=0; tmp<=K; tmp++) {
        fprintf(outfile, "%s", c);
    }
    if (cr) {
        fprintf(outfile,"\n");
    }
}

void Print_Candidate(Candidate *Cand, Candidate *CurrCand, int Lev, int cells, int *code, int n) {
    int tmp, cu;
    TracesLevels *AuxLevel;
    
    VERB_PRINT("PrCand",3,FALSE)
    cu = 20;
    cu = cu - Digits(Lev);
    cu = cu - Digits(CurrLevel->liststart->keptname);
    cu = cu - Digits(CurrLevel->listend->keptname);
    cu = cu - Digits(Cand->keptname);
    
    fprintf(outfile,"%8d ",CurrCand->name % 10000000);
    Print_Line(cu, "-", FALSE);
    switch (tv.compstage) {
        case 1:
            fprintf(outfile, " %d, %d/%d -> %d) ", Lev % 10000, tv.exitname % 10000000, CurrLevel->listend->keptname % 10000000, Cand->keptname % 10000000);
            break;
            
        default:
            fprintf(outfile, " %d, %d/%d -> %d) ", Lev % 10000, CurrLevel->liststart->keptname % 10000000, CurrLevel->listend->keptname % 10000000, Cand->keptname % 10000000);
            break;
    }
    AuxLevel = FirstLevel;
    if (Lev < 6) {
        fprintf(outfile, "%s", " ");
        for (tmp=1; tmp<=Lev; tmp++, AuxLevel = AuxLevel->next) {
            fprintf(outfile, tv.digstring, Cand->lab[AuxLevel->tgtpos]+labelorg);
        }
    }
    else {
        fprintf(outfile, "%s", " ");
        for (tmp=1; tmp<4; tmp++, AuxLevel = AuxLevel->next) {
            fprintf(outfile, tv.digstring, Cand->lab[AuxLevel->tgtpos]+labelorg);
        }
        while (AuxLevel->level < Lev-2) {
            AuxLevel = AuxLevel->next;
        }
        fprintf(outfile, "... ");
        for (tmp=Lev-2; tmp<=Lev; tmp++, AuxLevel = AuxLevel->next) {
            fprintf(outfile, tv.digstring, Cand->lab[AuxLevel->tgtpos]+labelorg);
        }
    }
    fprintf(outfile, "%s", "| ");
    if (code) {  // eventualmente rimuovere
        if (cells < n) {
            fprintf(outfile, "{C%d-S%d-K%d} ", cells, CLEANUP_CODES(Cand->singcode),*code);
        } else {
            fprintf(outfile, "{N%d-K%d-discrete} ",Cand->name,*code);
        }
    } else {
        if (cells < n) {
            fprintf(outfile, "{C%d-S%d-K%d} ", cells, CLEANUP_CODES(Cand->singcode),Cand->code);
        } else {
            fprintf(outfile, "{N%d-K%d-discrete} ", Cand->name, Cand->code);
        }
    }
}

void Print_Skipped(Candidate *NextCand) {
    fprintf(outfile, " skipped (orbit[%d] = %d)\n",
            NextCand->vertex+labelorg, tv.currorbit[NextCand->vertex]+labelorg);
}

void Print_Refine(Candidate *NextCand) {
    fprintf(outfile, " REFINE (orbit[%d] = %d)\n", NextCand->vertex+labelorg, tv.currorbit[NextCand->vertex]+labelorg);
}

void Update_linelength(void) {
    if (CurrLevel->level < 12) {
        tv.linelgth = (tv.digits+1)*CurrLevel->level+16;
    }
    else {
        tv.linelgth = (tv.digits+1)*10+20;
    }
    return;
}

void PrintNestedVects(int *v, int *w, int z, int n, int l) {
    int i;
    printf(" [");
    for (i = z; i<n; i++)
        printf(" %d", v[w[i]]+l);
    printf(" ] ");
    return;
}

void Print_Indivs(Candidate *Cand, int k, boolean r) {
    int i;
    TracesLevels *Lev;
    
    Lev = FirstLevel;
    fprintf(outfile,"Cand(%d): [", Cand->name);
    for (i=0; i<k; i++) {
        fprintf(outfile," %d",Cand->lab[Lev->tgtpos]+labelorg);
        Lev = Lev->next;
    }
    fprintf(outfile," ]");
    if (r) fprintf(outfile,"\n");
}

void PrintVect(int *v, int z, int n, int l, boolean r) {
    int i, j;
    
    j=0;
    printf(" [");
    for (i = z; i<n; i++) {
        printf(" %d", v[i]+l);
        j += log10(v[i]);
        if (j>220) {
            fprintf(outfile, "\n");
            j=0;
        }
    }
    printf(" ] ");
    if (r) {
        printf("\n");
    }
    return;
}

void Print2Vect(int *v, int *w, int z, int n, int l, boolean r) {
    int i;
    printf(" [");
    for (i = z; i<n; i++)
        printf(" \033[34m%d\033[0m (%d)", v[i], w[i]+l);
    printf(" ] ");
    if (r) {
        printf("\n");
    }
    return;
}

void Free_Part(Partition *Part) {
    if (Part) {
        if (Part->cls) free(Part->cls);
        if (Part->inv) free(Part->inv);
        free(Part);
    }
}

void Free_Cand(Candidate *Cand) {
    if (Cand) {
        if (Cand->lab) free(Cand->lab);
        if (Cand->invlab) free(Cand->invlab);
        free(Cand);
    }
}

int Digits(int x) {
    if (x == 0) {
        return 1;
    } else {
        return (int)log10(x)+1;
    }
}

void UpdateLabInv(Candidate *Cand, int cell, int size) {
    int i;
    int *lab;
    
    lab = Cand->lab+cell;
    sortints(lab, size);
    for (i = 0; i < size; i++) {
        Cand->invlab[lab[i]] = cell+i;
    }
}

void ExitFromCompstage(Candidate *CurrCand, Candidate *NextCand, int n, int which) {
    Candidate *AuxCand, *AuxCandNext;
    searchtrie *father;
    
    VERB_PRINT("EX0",3,FALSE)
    
    tv.exitname = CurrCand->keptname;
    tv.explev_done = IndivLevel->level+1;
    
    if (which == 0) {
        NextCand->stnode = searchtrie_make(NextCand->name, NextCand->vertex, NextCand->level, CurrCand->stnode, n);
        AutRoot = NextCand->stnode;
    } else {
        AutRoot = NextLevel->listend->stnode;
    }
    
    VERBOSITY(2) {
        switch (which) {
            case 0:
                fprintf(outfile, "==-");
                break;
            case 1:
                fprintf(outfile, "=-=");
                break;
            case 2:
                fprintf(outfile, "-==");
                break;
                
            default:
                break;
        }
    }
    
    /* Remove Duplicates from NextLevel and Restore NextLevel to CurrLevel */
    father = CurrCand->stnode;
    AuxCand = NextLevel->liststart;
    NextLevel->liststart = NextLevel->listend = NULL;
    while (AuxCand) {
        AuxCandNext = AuxCand->next;
        if (father == AuxCand->stnode->father) {
            AuxCand->next =  GarbList;
            GarbList = AuxCand;
        } else {
            father = AuxCand->stnode->father;
            AuxCand->name = father->name;
            AuxCand->stnode = father;
            AuxCand->vertex = AuxCand->lab[CurrLevel->tgtpos];
            if (!NextLevel->liststart) {
                NextLevel->liststart = NextLevel->listend = AuxCand;
            } else {
                NextLevel->listend->next = AuxCand;
                NextLevel->listend = AuxCand;
            }
            NextLevel->listend->next = NULL;
        }
        AuxCand = AuxCandNext;
    }
    
    /* Move NextLevel to CurrLevel */
    if (NextLevel->liststart) {
        NextLevel->listend->next = CurrLevel->liststart;
        CurrLevel->liststart = NextLevel->liststart;
        CurrLevel->listcounter += NextLevel->listcounter;
        NextLevel->liststart = NextLevel->listend = NULL;
    }
    
    /* Set CodeArray = NULL */
    memset(CodeArray, 0, num_codes*sizeof(Codes));
    
    ExpathLevel->next = NULL;
    
    tv.compstage = 1;
    TempOrbits = NULL;
    
    return;
}

void SetOrbitSizes(int *OSizes, int *Orbs, int n) {
    int i;
    memset(OSizes, 0, n*sizeof(int));
    for (i=0; i<n; i++) {
        OSizes[Orbs[i]]++;
    }
}

int FindOrbitSize(int *Orbs, int v, int n) {
    int i,o,c;
    
    c = 0;
    o = Orbs[v];
    for (i=0; i<n; i++) {
        if (Orbs[i] == o) {
            c++;
        };
    }
    return c;
}

searchtrie* Find_Node(searchtrie *Node, int val) {
    searchtrie *AuxNode;
    
    AuxNode = Node->first_child;
    while (AuxNode) {
        if (AuxNode->vtx == val) {
            return AuxNode;
        }
        AuxNode = AuxNode->next_sibling;
    }
    return NULL;
}

void Schreier_Use(Candidate *CurrCand, int n) {
    int gom_level;
    boolean group_complete_at_this_level, use_getorbitsmin, execute_getorbitsmin;
    
    VERB_PRINT("SCH_USE",3,FALSE)
    
    ti.minimalinorbits = TRUE;
    /* the group has been entirely computed up to the current level (at least) */
    if (tv.options->weighted) {
        group_complete_at_this_level = FALSE;
    } else {
        group_complete_at_this_level = ((tv.group_lev >= NextLevel->level)
                                        && (FixedBase(fix, CurrCand, 0, CurrLevel->level)));
    }
    if (group_complete_at_this_level) {
        fprintf(outfile, " COMPLETE ");
        tv.nfix = CurrLevel->level;
        tv.currorbit = findcurrorbits(gpB, tv.nfix);
    } else {
        /* should getorbitsmin be used (step 1)? */
        use_getorbitsmin = ((!ti.identitygroup) &&
                            (((CurrLevel->liststart != CurrLevel->listend) &&
                              (NextLevel->tgtsize > 10)) || (TCellLevel->level <=10)));
        if (use_getorbitsmin) {
            TempOrbits = NULL;
            tv.samepref = FixBase(fix, CurrCand, 0, CurrLevel->level);
            /* should getorbitsmin be used (step2)? */
            execute_getorbitsmin = ((tv.samepref != tv.nfix) || ti.thegrouphaschanged);
            
            if (execute_getorbitsmin) {
                VERB_TIME_MINUS(2,tvc.schreier1);
                VERB_PRINT("GOM0",3,FALSE)
                gom_level = getorbitsmin(fix, tv.nfix, gpB, &gensB, &tv.currorbit,
                                         CurrCand->lab+NextLevel->tgtcell, NextLevel->tgtsize, n, TRUE);
                VERB_TIME_PLUS(2,tvc.schreier1);
                ti.thegrouphaschanged = FALSE;
                if (gom_level < tv.nfix) {
                    VERBOSITY(4) fprintf(outfile, " is NOT minimal in orbits\n");
                    Adjust_not_minimal_in_orbits(CurrCand, gom_level, n);
                }
            }
            else {
                tv.currorbit = findcurrorbits(gpB, tv.nfix);
            }
        }
        else {
            TempOrbits = WorkArray1;
            memcpy(TempOrbits, IDENTITY_PERM, n*sizeof(int));
            memcpy(TempOrbList, IDENTITY_PERM, n*sizeof(int));
            tvc.conta1++;
            tv.currorbit = TempOrbits;
        }
    }
}

void Order_Cell(Candidate *Cand, Partition *Part, int vtx) {
    int i, k;
    int ngh[2];
    int ngh1;
    
    VERB_PRINT("OC",3,FALSE)
    
    if (CellMarkers1[vtx] != tv.markcell1) {
        CellMarkers1[vtx] = tv.markcell1;
        if (CellMarkers2[vtx] == tv.markcell2) {
            Place(vtx, Cand, Part, FALSE);
            i = 0;
            for (k=0; k<TheGraph[vtx].d; k++) {
                ngh1 = TheGraph[vtx].e[k];
                if (CellMarkers2[ngh1] == tv.markcell2) {
                    ngh[i++] = ngh1;
                }
            }
            if ((i == 2) && (Cand->invlab[ngh[0]] > Cand->invlab[ngh[1]])) {
                ngh1 =ngh[0];
                ngh[0] = ngh[1];
                ngh[1] = ngh1;
            }
            for (k=0; k<i; k++) {
                Order_Cell(Cand, Part, ngh[k]);
            }
        }
    }
    return;
}

void Discretize(Candidate *Cand, Partition *Part, int n) {
    int i, j, vtx;
    
    VERB_PRINT("DISCR",3,FALSE)
    
    memcpy(CanonIndices, IDENTITY_PERM, n*sizeof(int));
    SETMARK(CellMarkers1, tv.markcell1);
    SETMARK(CellMarkers2, tv.markcell2);
    
    for (i=0; i<n; i+=Part->cls[i]) {
        if (Part->cls[i] > 1) {
            for (j=i; j<i+Part->cls[i]; j++) {
                CellMarkers2[Cand->lab[j]] = tv.markcell2;
            }
        }
    }
    for (i=0; i<n; i+=Part->cls[i]) {
        if (Part->cls[i] > 1) {
            for (j=i; j<i+Part->cls[i]; j++) {
                vtx = Cand->lab[j];
                Order_Cell(Cand, Part, vtx);
            }
        }
    }
}

/*****************************************************************************
 *                                                                            *
 *  updatecan_traces(g,canong,lab,invlab,samerows,weighted) sets canong=g^lab,  *
 *  assuming the first samerows vertices of canong are ok already.            *
 *  Also assumes contiguity and ample space in canong.                        *
 *  Assumes invlab[] holds the inverse of lab[]                               *
 *                                                                            *
 *****************************************************************************/

void
updatecan_traces(sparsegraph *g, sparsegraph *canong,
                 int *lab, int *invlab, int samerows, boolean weighted)
{
    int *d,*e,*w;
    int *cd,*ce,*cw;
    int i,dli,n;
    size_t *v,*cv,vli,j,k;
    
    if (weighted) {
        SWG_VDE(g,v,d,e,w);
        SWG_VDE(canong,cv,cd,ce,cw);
    } else {
        SG_VDE(g,v,d,e);
        SG_VDE(canong,cv,cd,ce);
        if (canong->w) {
            free(canong->w);
            canong->w = NULL;
        }
    }
    n = g->nv;
    
    canong->nv = n;
    canong->nde = g->nde;
    
    if (samerows == 0) k = 0;
    else               k = cv[samerows-1]+cd[samerows-1];
    
    for (i = samerows; i < n; ++i)
    {
        cv[i] = k;
        cd[i] = dli = d[lab[i]];
        vli = v[lab[i]];
        for (j = 0; j < dli; ++j) {
            ce[k] = invlab[e[vli+j]];
            if (weighted) {
                cw[k] = w[vli+j];
            }
            k++;
        }
    }
}

/*****************************************************************************
 *                                                                            *
 *  comparelab_traces(g,lab1,invlab1,lab2,invlab2,cls) compares               *
 *  g^lab1 to g^lab2 and returns -1,0,1 according to the comparison.          *
 *  invlab1[] and invlab2[] are assumed to hold inverses of lab1,lab2.        *
 *                                                                            *
 *****************************************************************************/

int
comparelab_traces(sparsegraph *g,
                  int *lab1, int *invlab1, int *lab2, int *invlab2, int *cls)
{
    int d1,*e1,d2,*e2;
    int i,j,k,n,c,end;
    int mina;
    
    n = g->nv;
    
    for (c=0; c<n; c+=cls[c])
    {
        end = c+cls[c];
        for (i = c; i < end; ++i)
        {
            e1 = g->e + g->v[lab1[i]];
            d1 = g->d[lab1[i]];
            e2 = g->e + g->v[lab2[i]];
            d2 = g->d[lab2[i]];
            if (d1 < d2) return -1;
            else if (d1 > d2) return 1;
            
            SETMARK(Markers,tv.mark)
            mina = n;
            for (j = 0; j < d1; ++j) Markers[invlab1[e1[j]]] = tv.mark;
            
            for (j = 0; j < d1; ++j)
            {
                k = invlab2[e2[j]];
                if (Markers[k] == tv.mark)  Markers[k] = -1;
                else if (k < mina) mina = k;
            }
            if (mina != n)
            {
                for (j = 0; j < d1; ++j)
                {
                    k = invlab1[e1[j]];
                    if ((Markers[k] == tv.mark) && (k < mina)) return -1;
                }
                return 1;
            }
        }
    }
    return 0;
}

