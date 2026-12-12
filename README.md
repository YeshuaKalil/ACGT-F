# Algoritmo ACGT-F

O intuito deste programa é realizar uma comparação entre cadeias nucleotídeas de diversos genes bacterianos. Dessa comparação, são geradas matrizes de similaridade e frequência no uso de códons, que são utilizadas para o preenchimento de matrizes de distância que definem as posições de cada par de genes em um plano.

O arquivo de saída contém os dados gerados, e o programa mostra uma representação gráfica dos genes feita utilizando a biblioteca raylib.h (https://github.com/raysan5/raylib/tree/master), posicionados entre si de acordo com as matrizes de distância. Subentende-se que os arquivos de entrada estão no formato *FASTA*, e que contêm genes ortólogos entre si.

## Instruções de como rodar
Após baixar e extrair o arquivo compactado do projeto, coloque dentro do diretório "genes\" a pasta com todos os arquivos de entrada. Em seguida, acesse a raiz do projeto pelo terminal e digite o seguinte comando:

- ".\bin\Debug\ACGT-F <nome_pasta>\\"

Após pressionar a tecla Enter, será aberta uma janela para a visualização do gráfico, e a tabela com os dados coletados aparecerá dentro de "resultados\".
