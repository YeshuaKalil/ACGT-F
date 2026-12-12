#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "metodos.h"

// Método de leitura de arquivo, guarda o tamanho e retorna a sequência do gene
char *lerArquivo(char *nomeArquivo, int *tam){
    FILE *arquivo = fopen(nomeArquivo, "r");
    if(arquivo == NULL){
        printf("Erro ao abrir o arquivo %s.\n", nomeArquivo);
        return NULL;
    }

    
    while (fgetc(arquivo) != '\n')
        if (feof(arquivo)) {
            printf("Arquivo %s vazio.\n", nomeArquivo);
            fclose(arquivo);
            return NULL;
        }

    char *sequencia = (char *)malloc(sizeof(char) *100);
    char linha[100];

    if(fscanf(arquivo, "%99s", linha) != EOF){
        strcpy(sequencia, linha);
    }
    while(fscanf(arquivo, "%99s", linha) != EOF){
        *tam = strlen(sequencia)+strlen(linha);
        char *temp = (char *)realloc(sequencia, sizeof(char) * (*tam+1));
        sequencia = temp;
        strcat(sequencia, linha);
    }
    *tam = strlen(sequencia);

    fclose(arquivo);
    return sequencia;
}

/* Métodos para cálculo de similaridade */

// Comparação de bases iguais/diferentes
int p(char *s, char *t, int i, int j){
	if(s[i-1] == t[j-1]) return bi;
	return bd;
}

// Pegar maior valor
int max(int a, int b, int c){
	if(a>b && a>c) return a;
	if(b>c) return b;
	return c;
}

// Similaridade Global
int similaridade(char *s, char *t){
	//Criação de variáveis e matriz com alocação dinâmica
	int m = strlen(s), n = strlen(t), i, j;
	int **a = (int **) malloc(sizeof(int*)*(m+1));
	for(i=0;i<m+1;i++){
		a[i] =  (int*) malloc(sizeof(int)*(n+1));
	}

	// Prenchimento da matriz
	for(i=0;i<=m;i++){
		a[i][0] = i*g;
	}
	for(j=0;j<=n;j++){
		a[0][j] = j*g;
	}
	for(i=1;i<=m;i++){
		for(j=1;j<=n;j++){
			a[i][j] = max(a[i-1][j]+g, a[i-1][j-1] + p(s, t, i, j), a[i][j-1]+g);
		}
	}
	// Chamada da função de alinhamento e impressão
	int tam = 0, melhor = a[m][n];

	// Liberar memória
    for(i=0; i<=m; i++)
        free(a[i]);

    free(a);

	// Retornar similaridade
	return melhor;
}

// Método para calcular a similaridade entre os genes
double **calcularSimilaridades(GENE **arquivos, int n){
    // Alocamento da matriz de similaridade e definição de variáveis
    double **matriz;
    int i, j;
    matriz = (double **) malloc(sizeof(double*)*n);
    for(i=0;i<n;i++)
        matriz[i] =  (double*) malloc(sizeof(double)*n);
    
    // Cálculo da similaridade entre os genes, preenchendo matriz e guardando índice do gene com maior total de similaridade
    for(i=0;i<n;i++){
        int soma = 0;
        for(j=0;j<n;j++){
            if(i==j){
                matriz[i][j] = 1;
            } else {
                // Subtrair maxima similaridade para garantir que será >=0, dividir pela minima similaridade para ficar entre -1 e 0 e por fim converter em módulo
                int maxSim, minSim;
                if(i>j) maxSim = arquivos[j]->tam * bi + abs(arquivos[i]->tam - arquivos[j]->tam) * g;
                else maxSim = arquivos[i]->tam * bi + abs(arquivos[i]->tam - arquivos[j]->tam) * g;
                if(i>j) minSim = arquivos[j]->tam * bd + abs(arquivos[i]->tam - arquivos[j]->tam) * g;
                else minSim = arquivos[i]->tam * bd + abs(arquivos[i]->tam - arquivos[j]->tam) * g;

                // Matriz normalizada
                matriz[i][j] = 1 - ((double)(similaridade(arquivos[i]->sequencia, arquivos[j]->sequencia) - maxSim)/(minSim - maxSim));
            }
        }
    }

    // Retornar matriz de similaridade
    return matriz;
}

/* Métodos para cálculo de frequência */

// Método para calcular a frequência de cada códon em uma sequência
void acharFreq(char *sequencia, int tam, double *freq, char codons[64][4]){
    int i, j;
    for(i=0;i<64;i++){
        freq[i] = 0;
    }
    for(i=0;i<tam-2;i+=3){
        for(j=0;j<64;j++){
            int k;
            for(k=0;k<3;k++){
                if(sequencia[i+k] != codons[j][k]){
                    break;
                }
            }
            if(k == 3){
                freq[j]++;
                break;
            }
        }
    }
    for(i=0;i<64;i++){
        freq[i] = freq[i]/(tam/3);
    }
    
}

// Método para calcular a distancia de frequencia entre os genes
double **calcularDistFreq(GENE **arquivos, int n){
    // Alocamento da matriz de freq e definição de variáveis
    double **matriz;
    int i, j;
    matriz = (double **) malloc(sizeof(double*)*n);
    for(i=0;i<n;i++)
        matriz[i] =  (double*) malloc(sizeof(double)*n);
    
    // Cálculo das distancias de frequencia entre os genes, preenchendo matriz
    for(i=0;i<n;i++){
        int soma = 0;
        for(j=0;j<n;j++){
            if(i==j){
                matriz[i][j] = 0;
            } else {
                int k;
                double dist=0;
                for(k=0;k<64;k++){
                    dist += pow(arquivos[i]->freq[k] - arquivos[j]->freq[k], 2);
                }

                // A inversão da distância serve para uma melhor visualização do grafico
                matriz[i][j] = 1 - pow(dist, 0.5);
            }
        }
    }


    // Retornar matriz de distancias de frequencia
    return matriz;
}

/* Métodos para geração de tabela */

// Método para gerar a tabela com os dados dos genes e similaridade em novo arquivo
void gerarTabela(GENE **arquivos, int n, double **similaridade, char codons[64][4], char *nome){
    // Construir caminho para o arquivo
    char path[] = "resultados\\",  ext[] = ".txt";
    int tamPath = strlen(path), tamEnt = strlen(nome)-1, tamExt = strlen(ext);
    char *nomeArq = (char *) malloc(sizeof(char)*(tamPath+tamEnt+tamExt+1));
    strcpy(nomeArq, path);
    strncat(nomeArq, nome, tamEnt);
    strcat(nomeArq, ext);
    FILE *arquivo = fopen(nomeArq, "w");
    if(arquivo == NULL){
        printf("Erro ao criar o arquivo %s.\n", nomeArq);
        return;
    }

    int tamDir = 6;
    int parteDir = tamDir+tamEnt+1; // Tamanho de genes\nome_pasta\, para cortar quando mostrar o nome na tabela


    // Cabeçalho da tabela
    fprintf(arquivo, "%-30.25s%-30.25s", "Nome do Gene", "Tamanho");
    for(int j=0;j<n;j++){
        int totalTam = strlen(arquivos[j]->nome+parteDir) - tamExt;
        if(totalTam>25) totalTam = 25;
        fprintf(arquivo, "%-30.*s", totalTam, arquivos[j]->nome + parteDir);
    }
    for(int i=0;i<64;i++){
    	fprintf(arquivo, "%-30.25s", codons[i]);
    }
    fprintf(arquivo, "\n");

    // Preenchimento da tabela com os dados dos genes e similaridade
    for(int i=0;i<n;i++){
        int totalTam = strlen(arquivos[i]->nome+parteDir) - tamExt;
        if(totalTam>25) totalTam = 25;
        fprintf(arquivo, "%-30.*s%-30d", totalTam, arquivos[i]->nome + parteDir, arquivos[i]->tam);
        for(int j=0;j<n;j++){
             fprintf(arquivo, "%-30.5f", similaridade[i][j]);
        }
        for(int j=0;j<64;j++){
             fprintf(arquivo, "%-30.5f", arquivos[i]->freq[j]);
        }
        fprintf(arquivo, "\n");
    }

    fclose(arquivo);
    free(nomeArq);
}