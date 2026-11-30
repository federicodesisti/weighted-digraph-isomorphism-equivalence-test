#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_LINE_LENGTH 4
#define NUM_TRIPLES 57

int main(int argc, char **argv)
{
    char *path;
    char line[NUM_TRIPLES][MAX_LINE_LENGTH-1];
    unsigned int line_count = 0;
    int t1,t2,i,j;
    
    if (argc < 1)
        return EXIT_FAILURE;
    path = argv[1];
    
    /* Open file */
    FILE *file = fopen(path, "r");
    
    if (!file)
    {
        perror(path);
        return EXIT_FAILURE;
    }

    /* Get each line until there are none left */
    while (fgets(line[line_count], MAX_LINE_LENGTH, file))
    {
        if (line_count != NUM_TRIPLES) {
            /* Print each line */
//            fprintf(stderr,"Triple[%02d]: %s\n", line_count, line[line_count]);
//            printf("\n");
            line_count++;
        } else {
            /* System complete */
            line_count = 0;
//            fprintf(stdout,"n=%d $=0 g\n",NUM_TRIPLES);
            for (t1=0; t1<NUM_TRIPLES; t1++) {
                fprintf(stdout,"%2d : ",t1);
                for (t2=t1+1; t2<NUM_TRIPLES; t2++) {
                    for (i=0; i<3; i++) {
                        for (j=0; j<3; j++) {
                            if (line[t1][i] == line[t2][j]) break;
                        }
                        if (j<3) {
                            break;
                        }
                    }
                    if (i<3) {
                        fprintf(stdout," %d",t2);
                    }
                }
                fprintf(stdout,";\n");
            }
        }
    }
//    fprintf(stdout,"%d\n", EOF);
    /* Close file */
    if (fclose(file))
    {
        return EXIT_FAILURE;
        perror(path);
    }
}
