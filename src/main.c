/****   Algoritmo ACGT-F   ****/

// Para fazer: Corrigir concatenações (alocar corretamente)
// Para fazer: Corrigir método de geração de tabela


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <dirent.h>
#include "raylib.h"
#include "resource_dir.h"	// utility header for SearchAndSetResourceDir
#include "metodos.h"

// Método Principal do programa, coleta os arquivos de genes passados como argumento e armazena suas informações na estrutura GENE
int main(int argc, char *argv[]){
    GENE **arquivos = (GENE **) malloc(sizeof(GENE *));
    int arqs = 0;
    char codons[64][4] = {"AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT",
                    "AGA", "AGC", "AGG", "AGT", "ATA", "ATC", "ATG", "ATT",
                    "CAA", "CAC", "CAG", "CAT", "CCA", "CCC", "CCG", "CCT",
                    "CGA", "CGC", "CGG", "CGT", "CTA", "CTC", "CTG", "CTT",
                    "GAA", "GAC", "GAG", "GAT", "GCA", "GCC", "GCG", "GCT",
                    "GGA", "GGC", "GGG", "GGT", "GTA", "GTC", "GTG", "GTT",
                    "TAA", "TAC", "TAG", "TAT", "TCA", "TCC", "TCG", "TCT",
                    "TGA", "TGC", "TGG", "TGT", "TTA", "TTC", "TTG", "TTT"};

    
	int i, j;
    if(argc != 2){
        printf("Comando: .\\bin\\Debug\\ACGT+F.exe <nome_pasta>\\.\n");
        return 1;
    } else {

        DIR *dir;
        struct dirent *ent;
        char path[] = "src\\";
        strcat(path, argv[1]);

        if ((dir = opendir (path)) != NULL) {
            /* print all the files and directories within directory */
            while ((ent = readdir (dir)) != NULL) {
                if(strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0) continue;
                arqs++;

                int tam = 0;
                arquivos = realloc(arquivos, sizeof(GENE *)*arqs);
                arquivos[arqs-1] = malloc(sizeof(GENE));
                arquivos[arqs-1]->nome = strdup(path);
                strcat(arquivos[arqs-1]->nome, strdup(ent->d_name));
                // Leitura do arquivo e armazenamento da sequência e tamanho
                arquivos[arqs-1]->sequencia = lerArquivo(arquivos[arqs-1]->nome, &tam);
                arquivos[arqs-1]->tam = tam;
                // Cálculo da composição GC e frequência de códons
                calcularGC(arquivos[arqs-1]->sequencia, arquivos[arqs-1]->tam, &arquivos[arqs-1]->GC);
                acharFreq(arquivos[arqs-1]->sequencia, arquivos[arqs-1]->tam, &arquivos[arqs-1]->freq[0], codons);
            }
            closedir (dir);
        } else {
            /* could not open directory */
            perror (path);
            return EXIT_FAILURE;
        }
    }

    // Cálculo da similaridade entre os genes
    int i_melhor = 0;
    double **similaridade = calcularSimilaridades(arquivos, arqs, &i_melhor);
    // printf("\nSimilaridade entre os genes:\n");
    // for(i=0;i<argc-1;i++){
    //     printf("%s: %d\n", arquivos[i]->nome, similaridade[i]);
    // }

    double **freq = calcularDistFreq(arquivos, arqs);

    int mc[5][5] = {
        {0, 10, 9, 10, 11},
        {10, 0, 4, 2, 11},
        {9, 4, 0, 4, 9},
        {10, 2, 4, 0, 11},
        {11, 11, 9, 11, 0}
    };

    // Geração de arquivo com tabela contendo todos os dados
    gerarTabela(arquivos, arqs, similaridade, codons);

	// Prencher vetor distância
	// int maxSim = arquivos[i_melhor-1]->tam*bi;
	// for(i=0;i<argc-1;i++){
	// 	if(i!=i_melhor) similaridade[i] = abs(similaridade[i]-maxSim);
	// }

	// Calcular passo
	// double direcao[argc-1][2], dir = 0;
	// for(i=0;i<argc-1;i++){
	// 	if(i!=i_melhor) dir += 360/(argc-2);
	// 	direcao[i][0] = cos(dir*PI/180) * similaridade[i]/100;
	// 	direcao[i][1] = sin(dir*PI/180) * similaridade[i]/100;
	// 	//printf("\nguyg: %d %d\n", similaridade[i]/100, dir);
	// }


	/* Criação da Janela*/

	// Tell the window to use vsync and work on high DPI displays
	SetConfigFlags(FLAG_VSYNC_HINT | FLAG_WINDOW_HIGHDPI);

	// Create the window and OpenGL context
	InitWindow(800, 600, "Visualizador de Genes");

	// Utility function from resource_dir.h to find the resources folder and set it as the current working directory so we can load from it
	SearchAndSetResourceDir("resources");

	// Load a texture from the resources directory
	Texture fundo = LoadTexture("eixos.png");
	
	// game loop
	while (!WindowShouldClose())		// run the loop until the user presses ESCAPE or presses the Close button on the window
	{
		// drawing
		BeginDrawing();

		// Setup the back buffer for drawing (clear color and depth buffers)
		ClearBackground(CLITERAL(Color){5,0,31,0});
        DrawTexture(fundo, 0, 0, WHITE);

		// draw some text using the default font
		//DrawText("", 200,200,20,WHITE);

		for(i=0; i<arqs; i++){
            for(j=0; j<arqs; j++){
                if(i != j){
                    int escala = 400;

                    float x = (float) escala * freq[i][j];
                    float y = (float) escala * similaridade[i][j];

                    Vector2 pos = { 200.0f+x, 500.0f-y };

                    float t = (float) mc[i][j] / 11.0f;

                    if(t > 1.0f) t = 1.0f;
                    if(t < 0.0f) t = 0.0f;

                    Color cor = {
                        (unsigned char)(255.0f * t),
                            0,
                        (unsigned char)(255.0f * (1.0f-t)),
                        255
                    };

                    DrawCircleV(pos, 10.0f, cor);
                }
            }
        }
		

		// draw our texture to the screen
		//DrawTexture(wabbit, 400, 200, WHITE);
		
		// end the frame and get ready for the next one  (display frame, poll input, etc...)
		EndDrawing();
	}

	// cleanup
	// unload our texture so it can be cleaned up
	UnloadTexture(fundo);

	// destroy the window and cleanup the OpenGL context
	CloseWindow();

	// Liberar memória
    for(i=0;i<arqs;i++){
        free(arquivos[i]->sequencia);
        free(arquivos[i]);
    }

    printf("\nPrograma finalizado com sucesso.\n");

    return 0;
}
