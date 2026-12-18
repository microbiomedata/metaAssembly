version 1.0
import "shortReads_assembly.wdl" as srma
import "make_interleaved_reads.wdl" as int

workflow jgi_metaAssembly {
    input {
        Boolean? shortRead
        String proj
        String? memory
        String? threads
        Array[String] input_files
        String bbtools_container = "microbiomedata/bbtools:39.03"
        String spades_container = "staphb/spades:4.0.0"
    }

    if (length(input_files) > 1) {
        call int.make_interleaved_reads {
            input:
                input_files = input_files,
                container = bbtools_container
        }
    }

    call srma.jgi_metaASM {
        input:
            memory = memory,
            threads = threads,
            input_file = if length(input_files) > 1 then make_interleaved_reads.interleaved_fastq else input_files[0],
            proj = proj,
            bbtools_container = bbtools_container,
            spades_container = spades_container
    }

    output {
        File sr_contig = jgi_metaASM.contig
        File sr_scaffold = jgi_metaASM.scaffold
        File sr_agp = jgi_metaASM.agp
        File sr_bam = jgi_metaASM.bam
        File sr_samgz = jgi_metaASM.samgz
        File sr_covstats = jgi_metaASM.covstats
        File sr_asminfo = jgi_metaASM.asminfo
        File sr_bbcms_fq = jgi_metaASM.bbcms_fastq
        File stats = jgi_metaASM.asmstats
    }
}

