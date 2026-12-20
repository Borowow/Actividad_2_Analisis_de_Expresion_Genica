<p align="left">19 de diciembre de 2027</p>





# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq
Autores: Danna Calcán, Edison Méndez, Albita Ordóñez, Boris Villacrés      

## Información de utilidad   

### Introducción    
<p align="jutify">La expresión génica depende de distintos factores, entre ellas se pueden destacar los factores celulares internos como niveles de metilación del ADN, actividad de los promotores, actividad de las polimerasas, localización celular, tipo de tejido. En condiciones de salud, los transcriptomas humanos, obtenidos por métodos de secuenciación ***masiva RNA-seq***, permiten tener base de comparación para analizar si la expresión ha cambiado cuando se presentan distintas condiciones. afecciones, enfermedades.    
En el presente repositorio abierto al público, se comparten los ***scripts, matrices, resultados, gráficos y demás documentación*** obtenidos durante el análisis de la expresión génica en perfiles de personajes ficticios de la seria animada "Los Simpsons" con condiciones de obesidad y peso normal (normo peso). El objetivo fue determinar los niveles de expresión de genes que podrían estar relacionados con la obesidad y su posible papel dentro de rutas metabólicas conocidas.</p>  

    
### Metdología    
El análisis se realizó de la siguiente manera:    

#### Control de calidad.
Se realizó a través de WSL creando un entorno específico donde se realizron los siguientes pasos:
- Control de calidad usando la herramienta **FastQC**.
- Aunque se observó una buena calidad de los datos, se realizó un filtro usando **Fastp** para calidad entre 20 y 35.
- Luego se realizó un nuevo control de calidad con **FasQC** y se generó un informe con MultiQC.


#### Alineación y Mapeo.
- Se realizó una correción de emparejamientos de los archivos filtrados con **FastQC** con **Seqkit**.
- Luego, se alineamiento de las muestras con un transcriptoma de referencia con la función **bwa**, los archivos .sam generados, fueron ordenados y transformados a formato .bam (**Samtools**).
- Con la herramienta **Qualimap** se generó un reporte de calidad de los alineamientos realizados.

#### Cuantificación de la expresión génica
- En esta etapa se creó una matriz del conteo de la expresión de los genes con herramientas como **featureCounts**
- El análisis de expresión génica se realizó con la herramienta **DESeq2**.
- Finalmente la representación gráfica de la expresión diferenciada se realizó a través de un **Volcano plot, PCA y Heatmap**.    

    Todos los informes, resultados, matrices y gráficos generados, se encuentran disponibles en este repositorio.


___________________________________________________________________________________________________
<p align="center">
<img width="389" height="280" alt="images" src="https://github.com/user-attachments/assets/0e204bd5-e7b3-4e61-9061-2f30c14b5c00" />
</p>



___________________________________________________________________________________________________
      
PDTA: Este es un ejercicio práctico, con datos modelados. No debe usarse como una fuente real para diagnósticos ni investigación.
