set -e
rm -rf tmp && mkdir tmp
mmseqs easy-cluster data/raw/ecoli_anticrispr.fasta module1/results/clusters/all50 tmp --min-seq-id 0.5 -c 0.7
rm -rf tmp module1/results/clusters/all50_all_seqs.fasta
echo "Clusters:" $(grep -c ">" module1/results/clusters/all50_rep_seq.fasta)
