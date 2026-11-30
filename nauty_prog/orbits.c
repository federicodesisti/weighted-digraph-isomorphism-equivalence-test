#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <stdbool.h>

int main()
{
    // var definition
    int dim, row = 0, count = 0, max = 50, maxstring = 500;
    size_t line_buf_size = 0;
    char ch,file_name_input[max], file_name_output[max+20], dim_string[10], *line_buf = NULL;
    FILE *input, *output;

    //opening the input file
    printf("Enter the name of the file wich has the latin square's input\n");
    gets(file_name_input);
    input = fopen(file_name_input, "r"); // read mode
    if (input == NULL)
    {
        perror("Error while opening the input file.\n");
        exit(EXIT_FAILURE);
    }

    //retrieving the dim
    printf("Enter the dim\n");
    gets(dim_string);
    dim = atoi(dim_string);

    //creating the output file
    sprintf(file_name_output, "orbits_of_%s",file_name_input);
    output = fopen(file_name_output, "w"); // write mode
    if (output == NULL)
    {
        perror("Error while opening the output file.\n");
        exit(EXIT_FAILURE);
    }

    //store the hash codes
    char hash [dim*dim][maxstring];
    for (int i=0; i<dim*dim; i++){
        do {
            getline(&line_buf, &line_buf_size, input);
        } while (line_buf[0] != '[' || line_buf[1] != 'T');  //getlines until you obtain an hash code that are assumed to be like[T...]
        strncpy(hash[i], line_buf, maxstring-1);    //store the hash code
        hash[i][maxstring-1] = '\0';
    }

    //compute the orbits
    int orbits[dim*dim][dim*dim+1], orb_dim = 0, hgi = 0, hash_group[dim*dim],tmp_i;
    bool new;
    for (int i=0; i<dim*dim; i++)  orbits[i][0] = 0; //first col represent the size of the orbit
    for (int i=0; i<dim*dim; i++)  hash_group[i] = -1; //hash_group represent a list of vertex with unprecented hash default is non existen ~ -1 ,hgi is its index
    for (int i=0; i<dim*dim; i++){
        new = true;
        for (int j=0; j<hgi; j++){
            tmp_i = hash_group[j];
            if (new == true && strcmp(hash[i], hash[tmp_i]) == 0){
                new = false;
                orb_dim = orbits[j][0] + 1;
                orbits[j][orb_dim] = i;
                orbits[j][0] = orb_dim;
            }
        }
        if (new == true){
            orbits[hgi][0] = 1;
            orbits[hgi][1] = i;
            hash_group[hgi] = i;
            hgi = hgi + 1;
        }
    }


    //print the results
    for (int i=0; i<hgi; i++){
        orb_dim = orbits[i][0];
        fprintf(output, "orbit number %d with hashcode %s\n", i, hash[hash_group[i]]);
        for (int j=1; j<=orb_dim; j++) fprintf(output,"%d  ",orbits[i][j]);
        fprintf(output,"\n\n");
    }
  
    // Free the allocated variables 
    free(line_buf);
    line_buf = NULL;
    fclose(input);
    fclose(output);

    printf("closing the program...\n");
    return 0;
}