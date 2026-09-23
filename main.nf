
include { ASAP } from './workflows/asap.nf'

workflow {
    def myFile = file("${projectDir}/vanboxtellab_ascii_art.txt")
    myFile.readLines().each { line ->
        println line
    }

    myFile = file("${projectDir}/asap_ascii_art.txt")
    myFile.readLines().each { line ->
        println line
    }

    ASAP()
}
