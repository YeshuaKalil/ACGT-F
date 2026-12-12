/****   Algoritmo ACGT-F   ****/

// Para fazer: Corrigir método de geração de tabela


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <dirent.h>
#include "raylib.h"
#include "resource_dir.h"	// utility header for SearchAndSetResourceDir
#include "metodos.h" // Métodos utilizados foram colocados em um arquivo separado

// typedef struct ordem{
//     GENE *gene;
//     struct ordem *prox;
// }ORDEM;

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

        // Construir caminho para o diretório com os arquivos
        char path[] = "genes\\"; // Diretório em que deve ser colocada a pasta com os genes
        int tamPath = strlen(path), tamEnt = strlen(argv[1]);
        char *newPath = (char *) malloc(sizeof(char)*(tamPath-1+tamEnt));
        int preencher;
        strcpy(newPath, path);
        strcat(newPath, argv[1]);

        // Leitura do diretório
        if ((dir = opendir (newPath)) != NULL) {
            // Para cada arquivo encontrado, criar um GENE
            while ((ent = readdir (dir)) != NULL) {
                if(strcmp(ent->d_name, ".") == 0 || strcmp(ent->d_name, "..") == 0) continue;

                // Inicializar arquivo
                arqs++;
                int tam = 0;
                arquivos = realloc(arquivos, sizeof(GENE *)*arqs);
                arquivos[arqs-1] = malloc(sizeof(GENE));
                // Guardar nome
                arquivos[arqs-1]->nome = malloc(sizeof(char)*(strlen(newPath)+strlen(ent->d_name)));
                strcpy(arquivos[arqs-1]->nome, strdup(newPath));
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
            /* Se houver falha ao tentar abrir diretório */
            perror (newPath);
            return EXIT_FAILURE;
        }
    }

    // Cálculo da similaridade entre os genes
    double **similaridade = calcularSimilaridades(arquivos, arqs);

    // Cálculo da distância da frequência entre os genes
    double **freq = calcularDistFreq(arquivos, arqs);

    int **ordens = calcularOrdem(similaridade, freq);
    for(i=0;i<arqs;i++){
        for(j=0;j<arqs;j++){
            printf("%d ", ordens[i][j]); 
        }
        printf("\n");
    }

    // Matriz de proximidade fixa
    int mc[5][5] = {
        {0, 10, 9, 10, 11},
        {10, 0, 4, 2, 11},
        {9, 4, 0, 4, 9},
        {10, 2, 4, 0, 11},
        {11, 11, 9, 11, 0}
    };

    // Geração de arquivo com tabela contendo todos os dados
    gerarTabela(arquivos, arqs, similaridade, codons);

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

        // Desenhar pares na tela
		for(i=0; i<arqs; i++){
            for(j=0; j<arqs; j++){
                if(i != j){
                    // Definir posição
                    int escala = 400;

                    float x = (float) escala * freq[i][j];
                    float y = (float) escala * similaridade[i][j];

                    Vector2 pos = { 200.0f+x, 500.0f-y };

                    float t = (float) mc[i][j] / 11.0f;

                    if(t > 1.0f) t = 1.0f;
                    if(t < 0.0f) t = 0.0f;

                    // Associar cor com base na matrix de proximidade
                    Color cor = {
                        (unsigned char)(255.0f * t),
                            0,
                        (unsigned char)(255.0f * (1.0f-t)),
                        255
                    };
                
                    // Desenhar ponto
                    DrawCircleV(pos, 10.0f, cor);
                }
            }
        }
		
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

        free(freq[i]);
        free(similaridade[i]);
    }

    free(freq);
    free(similaridade);

    // Encerrar programa
    printf("\nPrograma finalizado com sucesso.\n");

    return 0;
}
