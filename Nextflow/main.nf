// =============================================================================
// MLST-based phylogeny of staphylococcal genomes (Nextflow workflow)
//
// Nextflow counterpart of the Snakemake workflow in ../Snakemake.
//
// Overview of the workflow:
//
//   blastn -> filtres -> mlst -> mergeres -> unique -> tree
//
//   1. blastn   search the MLST locus queries in every genome assembly
//   2. filtres  filter the BLAST hits (query coverage)
//   3. mlst     assign alleles and a sequence type (ST) per genome
//   4. mergeres merge the MLST results of all genomes into one table
//   5. unique   extract one concatenated locus sequence per ST (FASTA)
//   6. tree     build a neighbour-joining (NJ) tree and draw it
//
// Parameters (params.*; set in nextflow.config or on the command line):
//   params.query      path/glob of the FASTA file(s) with MLST locus queries
//   params.genomesDir directory with the gzipped genome assemblies
//                     ({asmid}.fna.gz)
//   params.qcovs      minimum query coverage [%] kept by the filter
//   params.alleles    allele database (FASTA)
//   params.db         MLST scheme table (allele profiles -> ST)
//
// Software: every process (except mergeres) runs in an Apptainer/Singularity
// image from images/ (counterparts of the conda environments used in the
// Snakemake workflow). The Python scripts (filter.py, mlst.py, unique.py,
// tree.py) are called by name, so they must be on PATH: Nextflow adds the
// bin/ directory of the project to PATH automatically.
// =============================================================================

// Enable the strict (typed) syntax: typed process inputs/outputs and records
nextflow.enable.types = true

// Process blastn: nucleotide BLAST search of one query file in one genome
// (one task per query x genome combination). The gzipped genome is
// uncompressed on the fly and passed to blastn's stdin ('-subject -').
// Output: tab-separated table (-outfmt 6) with the columns given in `cols`
process blastn {
    container "${projectDir}/images/powb-blast.sif"
    
    input:
        // BLAST output columns (query ID, query length, subject ID,
        // alignment length, query coverage [%], identity [%], e-value,
        // aligned subject sequence)
        cols: String

        // query: query FASTA; asmid: genome assembly ID; subj: gzipped genome
        record( query: Path, asmid: String, subj: Path )
    
    output:
        // asmid is passed on so that the results can be tied to the genome
        record( asmid: asmid, blout: file("blastn_${asmid}.tsv") )
    
    script:
        """gunzip -c $subj |                    \
           blastn -evalue  0.01                 \
                  -outfmt  "6 ${cols}"          \
                  -query   $query               \
                  -subject -                    \
                  -out     blastn_${asmid}.tsv
        """
}

// Process filtres: filter the BLAST hits, keeping only those with at least
// `qcovs` percent query coverage (see filter.py)
process filtres {
    container "${projectDir}/images/powb-python.sif"
    
    input:
        cols: String
        qcovs: Integer
        record( asmid: String, blout: Path )
    
    output:
        record( asmid: asmid, fout: file("filter_${asmid}.tsv"))
    
    script:
        """filter.py                       \
           --qcovs   ${qcovs}              \
           --cols   "${cols}"              \
           --input   $blout                \
           --output  filter_${asmid}.tsv
        """
}

// Process mlst: assign the alleles and the sequence type (ST) of a genome
// using the filtered BLAST hits, the allele database and the MLST scheme
// table (see mlst.py)
process mlst {
    container "${projectDir}/images/powb-python.sif"
    
    input:
        // filtered hits (fout) of the genome (asmid)
        record(asmid: String, fout: Path)
        // allele database (FASTA)
        alleles: Path
        // MLST scheme: allele profiles and the corresponding STs
        db: Path
    
    output:
        file("mlst_${asmid}.tsv")
    
    script:
        """mlst.py --asmid $asmid \
                   --allelesdb $alleles \
                   --mlstdb $db \
                   --alleles $fout \
                   --output mlst_${asmid}.tsv
        """
}

// Process mergeres: merge the MLST result files of all genomes into one
// table. It has no script section: the code in `exec` runs inside Nextflow
// itself (no container needed). The header is taken from the first file and
// the header lines of the other files are skipped
process mergeres {
    input:
        // list of the MLST result files (one per genome)
        paths: List<Path>
    
    output:
        file('merged.tsv')
    
    exec:
        // File to be written in the task work directory
        def merged = task.workDir.resolve('merged.tsv')

        // Header line of the first file
        def header = paths.first().readLines().first()
        merged << header + '\n'

        // Append the data lines (everything except the header) of each file;
        // files with a header only are skipped
        paths.each { path ->
            def lines = path.readLines()
            if ( lines.size() > 1 ) {
                merged << lines.tail().join('\n') + '\n'
            }
        }
}

// Process unique: from the merged MLST results extract unique merged MLST
// loci sequences (one sequence per ST) to a FASTA file (see unique.py)
process unique {
    container "${projectDir}/images/powb-python.sif"
    
    input:
        input: Path
    output:
        file( "unique.fna" )
    script:
        """unique.py --input $input --output "unique.fna"
        """
}

// Process tree: compute a neighbour-joining (NJ) tree from the unique
// sequences and the merged MLST results and draw it (see tree.py)
// Outputs: the tree in Newick format and its image (PNG)
process tree {
    container "${projectDir}/images/powb-python.sif"
    
    input:
        input: Path
        input_m: Path
    
    output:
        newick = file("tree.newick")
        png    = file("tree.png")
    
    script:
        """tree.py --mlst $input_m \
        --seqs $input \
        --outtree tree.newick \
        --outvis tree.png
        """
}

// Main workflow: defines the channels and connects the processes
workflow {
    main:
        // BLAST output columns, shared by blastn and filtres
        def cols = 'qseqid qlen sseqid length qcovs pident evalue sseq'

        // Value channels: a single value reused by every task
        col_ch = channel.value(cols)
        cov_ch = channel.value(params.qcovs)
        q_ch   = channel.fromPath(params.query)
        // Queue channel: one item per genome assembly
        s_ch   = channel.fromPath(params.genomesDir + "/*.fna.gz")
        // Allele database and MLST scheme as single reusable files
        a_ch   = channel.value(file(params.alleles))
        db_ch  = channel.value(file(params.db))

        // Extract the assembly ID from the file name (the part before .fna)
        asm_s_ch = s_ch.map { path ->
            def asmid = (path.name =~ /(.+)\.fna/)[0][1]
            record( asmid: asmid, subj: path )
        }
        // All query x genome combinations: one blastn task for each
        in_ch = q_ch.combine(asm_s_ch)
        .map { query, rec ->
            record( query: query, asmid: rec.asmid, subj: rec.subj )
        }
        // Run BLAST and drop empty results (genomes with no hit)
        blout_ch = blastn(col_ch, in_ch).filter { rec -> rec.blout.size() > 0 }
        // Filter hits by query coverage
        fout_ch  = filtres(col_ch, cov_ch, blout_ch)
        // Assign alleles and ST for each genome
        mlst_out = mlst(fout_ch, a_ch, db_ch)
        // Wait for all MLST results, collect them into a list and merge
        merge_ch = mergeres( mlst_out.collect().map{ it -> it.toList() } )
        // One sequence per ST
        unique_out = unique(merge_ch)
        // NJ tree (inputs: unique sequences, merged MLST table)
        tree_out = tree(unique_out, merge_ch)
    
    // Files to be published (copied to the output directory) under names
    // used in the `output` block below
    publish:
        merge = merge_ch
        tree_newick = tree_out.newick
        tree = tree_out.png
}

// Publication of results: subdirectories of the output directory
// (outputDir; set it with -output-dir)
output {
    merge {
        path 'merge'
    }
    tree_newick {
        path 'tree'
    }
    tree {
        path 'tree'
    }
}



