#include <stdio.h>
#include <stdlib.h>

// Definição de parâmetros de similaridade (gap, bases iguais, bases diferentes)
#define g -2
#define bi 1
#define bd -1

// Estrutura GENE, para armazenar informações sobre um gene
typedef struct gene{
    char *nome;
    char *sequencia;
    int tam, GC;
    double freq[64];
}GENE;

typedef struct ordem{
  int info;
  struct ordem *prox;
} ORD;

ORD* insere(ORD *l, int elem);
void imprime(ORD *l);
void libera(ORD *l);
ORD* retira(ORD *l, int elem);

/* Método de leitura de arquivo, guarda o tamanho e retorna a sequência do gene */
char *lerArquivo(char *nomeArquivo, int *tam);

/* Métodos para cálculo de similaridade */

int p(char *s, char *t, int i, int j);
int max(int a, int b, int c);
int similaridade(char *s, char *t);
double **calcularSimilaridades(GENE **arquivos, int n);

/* Métodos para cálculo de frequência */

void acharFreq(char *sequencia, int tam, double *freq, char codons[64][4]);
double **calcularDistFreq(GENE **arquivos, int n);

/* Métodos para cálculo de composição GC */

void calcularGC(char *sequencia, int tam, int *GC);

int **calcularOrdem(double **similaridade, double **freq);

/* Métodos para geração de tabela */

void gerarTabela(GENE **arquivos, int n, double **similaridade, char codons[64][4]);