import argparse
import pysam
import regex
import os
import logging



# Define fuzzy regex patterns using the regex module
patterns={
"endpattern" : regex.compile(r'(AAA.*CCTCCTCAG){e<=1}'),  # Bookends of reads start and end 
"CAApattern" : regex.compile(r'(CAGCAACAGCCG){e<=1}'),
"CCApattern" : regex.compile(r'(CAGCCGCCACCG){e<=1}'),  # Interstitial identifiers

"Begpattern" : regex.compile(r'(CTTCCAGCAG)'),  # Start sequence
"Begpattern_e1" : regex.compile(r'(CTTCCAGCAG){e<=1}'),  # Start sequence with fuzzy match

"ENDpattern" : regex.compile(r'(CCGCCTCCTCAG)'),  # End sequence
"ENDpattern_e1" : regex.compile(r'(CCGCCTCCTCAG){e<=1}'),
#"ENDpattern_e2" : regex.compile(r'(CCGCCTCCTCAG){e<=2}'),

"MIDpattern" : regex.compile(r'(CAGCAACAGCCGCCACCG)'),
"MIDpattern_e1" : regex.compile(r'(CAGCAACAGCCGCCACCG){e<=1}'),
#"MIDpattern_CAA" : regex.compile(r'(CAG){e<=1}(CAA)(CAGCCGCCACCG){e<=1}'),
#"MIDpattern_CAA_e2" : regex.compile(r'(CAG){e<=1}(CAA)(CAGCCGCCACCG){e<=2}'),
#"MIDpattern_CCA" : regex.compile(r'(CAGCAACAGCCG){e<=1}(CCA)(CCGCCG){e<=1}'),
#"MIDpattern_CCA_e2" : regex.compile(r'(CAGCAACAGCCG){e<=2}(CCA)(CCGCCG){e<=1}'),

"NO_MIDpattern" : regex.compile(r'(CAGCAGCAGCCGCCGCCG)'),
"NO_MIDpattern_e1" : regex.compile(r'(CAGCAGCAGCCGCCGCCG){e<=1}'),

"start_e1":regex.compile(r'(CAGCAG){e<=1}')
}

def base_percent(base, seq ):
    percent = (seq.count(base) / len(seq)) * 100
    return(percent)

def fastQ_write(doc, read):
    doc.write(f"@{read.query_name}\n{read.query_sequence}\n+{read.query_name}\n{ pysam.array_to_qualitystring(read.query_qualities)}\n")





# Argument parser
parser = argparse.ArgumentParser(description="Extract reads with MAPQ 0 from BAM file.",formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("--BAM", required=True, help="BAM file to be investigated")
parser.add_argument("-dir", required=True, help="output directory")
args = parser.parse_args()

#open directory
outdir = args.dir

# checking if the directory demo_folder 
# exist or not and creates it if not
if not os.path.exists(outdir):
    os.makedirs(outdir)

# Configure the logger
logging.basicConfig(filename = f"{outdir}/stats", level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

logging.info("start")

# Open BAM file
bam_file = args.BAM
samfile = pysam.AlignmentFile(bam_file, "rb")

rev_BAM = bam_file.replace("_R1_", "_R2_")
#rev_BAM = args.BAMR
rev_samfile = pysam.AlignmentFile(rev_BAM, "rb")

#counts of total reads and 0 reads
read_count = 0
MAPQ0_read_count = 0

# Create output SAM file with header
output_sam = (f"{outdir}/0_MAPQ_reads.sam")
output_sam_non_0 = (f"{outdir}/non_0_MAPQ_and_recovered_reads.sam")

#open sam files for editing 
#sam file for totla end collection of reads
with pysam.AlignmentFile(output_sam_non_0, "w", header=samfile.header) as out_sam_non_0:
    #all reads that will be checked and recovered from
    with pysam.AlignmentFile(output_sam, "w", header=samfile.header) as out_sam:
        # sam file to collect all ecovered reads for seperate analysis not strictly required for core function
        with pysam.AlignmentFile((f"{outdir}/non_0_MAPQ_reads.sam"), "w", header=samfile.header) as zero_sam:
            # used to produce waterfall plots non core functions
            with open(f"{outdir}/RGT_all.fastq","w") as RGT_all:
                for read in samfile:
                    #sats on reads for log file
                    read_count += 1 
                    #fastq write to file
                    RGT_all.write(f"@{read.query_name}\n{read.query_sequence}\n+{read.query_name}\n{ pysam.array_to_qualitystring(read.query_qualities)}\n")
                    # mapping quality is set here and decides which reads are seperated for checking and recoverery
                    # files are sorted into correct SAM file
                    if read.mapping_quality == 0:
                        MAPQ0_read_count += 1
                        out_sam.write(read)
                    else:
                        out_sam_non_0.write(read)
                        zero_sam.write(read)

    samfile.close()
    # stats file
    logging.info(f"total reads: {read_count}")
    logging.info(f"reads with MAPQ score = 0: {MAPQ0_read_count}")
    
    samfile = pysam.AlignmentFile(output_sam, "r")

    #counts initialized for stats at end 
    all_reads=0
    reads_past_inital_bookend_screen=0
    reads_with_str_end_screen=0
    reads_with_mids=0
    reads_passing_QA=0
    agreed_mids=0
    no_mid_mid_sequencing_err_count=0
    no_mid_mid_PCR_err_count=0 
    Mid_e1_Mid_e1_PCR_err=0
    Mid_e1_Mid_e1_sequencing_err=0
    no_mid_e1_mid_sequencing_err_count=0
    no_mid_e1_mid_PCR_err_count=0
    Mid_Mid_CCG_unequal=0
    Mid_Mid_CCG_equal=0
    Mid_e1_Mid_CCG_unequal=0
    Mid_e1_Mid_CCG_equal=0
    no_mid_no_mid=0
    Mid_Mid_e1_CCG_unequal = 0
    Mid_Mid_e1_CCG_equal = 0
     
    mid_counts={
        "MIDpattern":0,
        "MIDpattern_e1":0,
        "MIDpattern_CAA":0,
        "MIDpattern_CCA":0,
        "NO_MIDpattern":0,
        "NO_MIDpattern_e1":0,
        "MIDpattern_CAA_e2":0,
        "MIDpattern_CCA_e2":0
    }

    rev_mid_counts={
        "MIDpattern":0,
        "MIDpattern_e1":0,
        "MIDpattern_CAA":0,
        "MIDpattern_CCA":0,
        "NO_MIDpattern":0,
        "NO_MIDpattern_e1":0,
        "MIDpattern_CAA_e2":0,
        "MIDpattern_CCA_e2":0
    }
    # list of patterns to allow iterating through
    MID_list=[
        (patterns["MIDpattern"],"MIDpattern"),
        (patterns["MIDpattern_e1"], "MIDpattern_e1"),
        #(patterns["MIDpattern_CAA"],"MIDpattern_CAA"),
        #(patterns["MIDpattern_CCA"],"MIDpattern_CCA"),
        (patterns["NO_MIDpattern"],"NO_MIDpattern"),
        (patterns["NO_MIDpattern_e1"],"NO_MIDpattern_e1"),
        #(patterns["MIDpattern_CCA_e2"],"MIDpattern_CCA_e2")
    ]
    
    rev_reads = {}
    compare = {}

    for read_2 in rev_samfile:
        if read_2.query_sequence != None:
            rev_reads[read_2.query_name] = read_2.query_sequence 

    # Open the input and output files
    with open(f"{outdir}/refined_fuzzy_sequences.csv", "w") as filtered:
        #fastq file out[ut for discarded reads
        with open (f"{outdir}/discarded_reads.fastq","w") as bad_fast:
            # SAM file for only the recovered reads 
            with  pysam.AlignmentFile(f"{outdir}/fuzzy_filtered_reads.sam", "w", header=samfile.header) as cat1:
                #fastq for recovered reads to be coverted to a waterfall
                with open(f"{outdir}/fuzzy_filter.fastq", "w") as fastq:
                    #csv file of all investigated reads
                    filtered.write(f"sample_name,MID_Type,old_refrence_allele,new_allele,CAG_tract,intrevening_seq,CCG_tract,lentgth_of_seq,alignment_score\n")
                    for read in samfile:
                        all_reads += 1
                        # Perform fuzzy match using regex module to find an end sequence is present
                        if read.query_sequence:
                            if patterns["ENDpattern_e1"].search(read.query_sequence): # and (CAApattern.search(read.query_sequence) or CCApattern.search(read.query_sequence)):
                                reads_past_inital_bookend_screen+=1
                                
                                seq = read.query_sequence

                                # Find beginning match
                                beg_match = patterns["Begpattern_e1"].search(seq)
                                if beg_match:
                                    startindex = beg_match.start()
                                else:
                                    startindex = -1  # Mark as not found
                                
                                # Find end match and write which error level matched
                                end_match = patterns["ENDpattern"].search(seq)
                                if end_match:
                                    ENDindex = end_match.start()
                                else:
                                    end_match = patterns["ENDpattern_e1"].search(seq)
                                    if end_match:
                                        ENDindex = end_match.start()
                                    else:  ENDindex = -1  # No match at all

                                # Only log data if both start and end were found
                                if startindex != -1 and ENDindex != -1:
                                    reads_with_str_end_screen += 1
                                    seq = seq[startindex:ENDindex+12]                        
                                    
                                    MIDindex = -1 

                                    for pattern, mid_name in MID_list:
                                        MIDmatch=pattern.search(seq)
                                        if MIDmatch:
                                            MIDindex = MIDmatch.start()
                                            MID_Type = mid_name
                                            mid_counts[mid_name] += 1
                                            break
                                                                
                                    if MIDindex!=-1:
                                        reads_with_mids += 1
                                        true_start=(patterns["start_e1"].search(seq))
                                        if len(true_start.group()) >6:
                                            true_start_index = (true_start.start())+1
                                        else: true_start_index = (true_start.start())
                                        
                                        CCG_tail = seq[MIDindex+15:-9]
                                       
                                        if len(CCG_tail) == 0: 
                                            fastQ_write(bad_fast, read)
                                            continue # should really be a try except block 
                                        
                                        C_percent = base_percent("C", CCG_tail)
                                        G_percent = base_percent("G", CCG_tail)

                                        if not (57.5 <= C_percent <= 76) or not (24 <= G_percent <= 42.9):
                                            fastQ_write(bad_fast, read)
                                            continue              

                                        CAG_start = seq[(true_start_index):MIDindex+3]
                                        if len(CAG_start) == 0: continue # should really be a try except block 
                                        
                                        C_percent = base_percent("C", CAG_start)
                                        A_percent = base_percent("A", CAG_start)
                                        G_percent = base_percent("G", CAG_start)
                                        
                                        if not (24 <= C_percent <= 42.9) or not (24 <= A_percent <= 42.9) or not (24 <= G_percent <= 42.9):
                                            fastQ_write(bad_fast, read)
                                            continue
                                        
                                        reads_passing_QA += 1

                                        CAG_tract = seq[true_start_index:MIDindex+3]

                                        if len(CAG_tract) % 3 != 0 or len(CCG_tail) % 3 != 0:
                                            fastQ_write(bad_fast, read)  # optional
                                            continue


                                        new_allel=(f"{(round(len(CAG_tract)/3))}_1_1_{round(len(CCG_tail)/3)}_2")
                                        
                                        
                                        mid_seq = seq[MIDindex+3:MIDindex+15]
                                        CCG_tract = seq[MIDindex+15:] #includes CCTCCTCAG motif at end compared to CCG_tail variable
                                        
                                        filtered.write(f"{read.query_name},{MID_Type},{read.reference_name},{new_allel},{CAG_tract},{mid_seq},{CCG_tract},{(len(seq[true_start_index:-3]))},{read.get_tag("AS")}\n")
                                        #quality_end =len(seq[true_start_index:-3])+true_start_index
                                        #quality_str = pysam.array_to_qualitystring(read.query_qualities[true_start_index:quality_end])
                                        
                                        
                                       # clean output## fastq.write(f"@{read.query_name}\n{seq[true_start_index:-3]}\n+{read.query_name}\n{quality_str}\n")
                                        
                                        rev_MIDmatch = None
                                        rev_MID_Type = "no_match"
                                        confirmed = False

                                        if read.query_name in rev_reads:
                                            for pattern, mid_name in MID_list:
                                                rev_seq = rev_reads[read.query_name]
                                                rev_MIDmatch=pattern.search(rev_seq)
                                                if rev_MIDmatch:
                                                    rev_MIDindex = rev_MIDmatch.start()
                                                    rev_mid_seq = rev_seq[rev_MIDindex+3:rev_MIDindex+15]
                                                    rev_MID_Type = mid_name
                                                    rev_mid_counts[mid_name] += 1
                                                    

                                                    rev_ENDmatch=patterns["ENDpattern"].search(rev_seq)
                                                    if rev_ENDmatch:
                                                        rev_ENDindex = rev_ENDmatch.start()
                                                    else:
                                                        rev_ENDmatch = patterns["ENDpattern_e1"].search(rev_seq)
                                                        if rev_ENDmatch:
                                                            rev_ENDindex = rev_ENDmatch.start()

                                                    if rev_ENDmatch == None:
                                                        break 

                                                    if MID_Type=="NO_MIDpattern" and rev_MID_Type=="MIDpattern":   

                                                        if len(mid_seq)+len(CCG_tract) == len(rev_seq[rev_MIDindex+3:rev_ENDindex+12]):
                                                            no_mid_mid_sequencing_err_count += 1
                                                            confirmed = True
                                                        else : no_mid_mid_PCR_err_count += 1
                                                        
                                                        '''
                                                        logging.info(f"FWD seq: {mid_seq}{CCG_tract}   {len(mid_seq)+len(CCG_tract)}")
                                                        logging.info(end_match.group())
                                                        logging.info(f"REV seq: {rev_seq[rev_MIDindex+3:rev_ENDindex+12]}   {len(rev_seq[rev_MIDindex+3:rev_ENDindex+12])}")
                                                        if rev_ENDmatch != None:
                                                            logging.info(rev_ENDmatch.group())
                                                        logging.info(f"\n")
                                                        '''
                                                        break

                                                    if MID_Type=="NO_MIDpattern_e1" and rev_MID_Type=="MIDpattern":   

                                                        if len(mid_seq)+len(CCG_tract) == len(rev_seq[rev_MIDindex+3:rev_ENDindex+12]):
                                                            no_mid_e1_mid_sequencing_err_count += 1
                                                            confirmed = True
                                                        else : no_mid_e1_mid_PCR_err_count += 1
                                                        
                                                        '''
                                                        logging.info(f"FWD seq: {mid_seq}{CCG_tract}   {len(mid_seq)+len(CCG_tract)}")
                                                        logging.info(end_match.group())
                                                        logging.info(f"REV seq: {rev_seq[rev_MIDindex+3:rev_ENDindex+12]}   {len(rev_seq[rev_MIDindex+3:rev_ENDindex+12])}")
                                                        if rev_ENDmatch != None:
                                                            logging.info(rev_ENDmatch.group())
                                                        logging.info(f"\n")
                                                        '''
                                                        break
                                                    

                                                    if MID_Type=="MIDpattern_e1" and rev_MID_Type=="MIDpattern_e1":   
                                                        if mid_seq == rev_mid_seq:
                                                             Mid_e1_Mid_e1_PCR_err+= 1
                                                             confirmed = True
                                                             if len(mid_seq)+len(CCG_tract) != len(rev_seq[rev_MIDindex+3:rev_ENDindex+12]):
                                                                new_allel=new_allel.split("_")
                                                                new_allel[3]=int(len(rev_seq[rev_MIDindex+15:rev_ENDindex+3])/3)
                                                                new_allel = (f"{new_allel[0]}_{new_allel[1]}_{new_allel[2]}_{new_allel[3]}_{new_allel[4]}")
                                                        else :  Mid_e1_Mid_e1_sequencing_err+= 1
                                                        
                                                        #logging.info(f"FWD seq: {mid_seq}{CCG_tract}   {len(mid_seq)+len(CCG_tract)}")
                                                        #logging.info(mid_seq)
                                                        #logging.info(f"REV seq: {rev_seq[rev_MIDindex+3:rev_ENDindex+12]}   {len(rev_seq[rev_MIDindex+3:rev_ENDindex+12])}")
                                                        #logging.info(rev_mid_seq)
                                                        #logging.info(f"\n")
                                                        
                                                        break
                                                    if MID_Type=="MIDpattern" and rev_MID_Type=="MIDpattern":
                                                        confirmed = True
                                                        
                                                        if len(mid_seq)+len(CCG_tract) != len(rev_seq[rev_MIDindex+3:rev_ENDindex+12]):
                                                            new_allel=new_allel.split("_")
                                                            new_allel[3]=int(len(rev_seq[rev_MIDindex+15:rev_ENDindex+3])/3)
                                                            new_allel = (f"{new_allel[0]}_{new_allel[1]}_{new_allel[2]}_{new_allel[3]}_{new_allel[4]}")
                                                            Mid_Mid_CCG_unequal += 1
                                                        else: Mid_Mid_CCG_equal += 1
                                                        break
                                                    if MID_Type=="MIDpattern_e1" and rev_MID_Type=="MIDpattern":
                                                        confirmed = True
                                                        if len(mid_seq)+len(CCG_tract) != len(rev_seq[rev_MIDindex+3:rev_ENDindex+12]):
                                                            new_allel=new_allel.split("_")
                                                            new_allel[3]=int(len(rev_seq[rev_MIDindex+15:rev_ENDindex+3])/3)
                                                            new_allel = (f"{new_allel[0]}_{new_allel[1]}_{new_allel[2]}_{new_allel[3]}_{new_allel[4]}")
                                                            Mid_e1_Mid_CCG_unequal += 1
                                                        else: Mid_e1_Mid_CCG_equal += 1  
                                                        break
                                                    
                                                    if MID_Type=="MIDpattern" and rev_MID_Type=="MIDpattern_e1":
                                                        
                                                        confirmed = True
                                                        if len(mid_seq)+len(CCG_tract) != len(rev_seq[rev_MIDindex+3:rev_ENDindex+12]):
                                                            new_allel=new_allel.split("_")
                                                            new_allel[3]=int(len(rev_seq[rev_MIDindex+15:rev_ENDindex+3])/3)
                                                            new_allel = (f"{new_allel[0]}_{new_allel[1]}_{new_allel[2]}_{new_allel[3]}_{new_allel[4]}")
                                                            Mid_Mid_e1_CCG_unequal += 1
                                                        else: Mid_Mid_e1_CCG_equal += 1  
                                                        break
                                                    
                                                    if MID_Type=="NO_MIDpattern" and rev_MID_Type=="NO_MIDpattern":
                                                        no_mid_no_mid += 1
                                                                                                           
                                            if new_allel in samfile.references and confirmed == True:
                                                read.reference_name = new_allel
                                                read.set_tag("YY", "recovered_read", value_type="Z")
                                                read.set_tag("YX", MID_Type, value_type="Z")
                                                read.set_tag("YZ", rev_MID_Type, value_type="Z")
                                                if MID_Type == rev_MID_Type: agreed_mids += 1 #diagnostic
                                                mid_compare_string = f"FWD: {MID_Type} vs REV: {rev_MID_Type}" #diagnostic
                                                if mid_compare_string in compare: #diagnostic
                                                    compare[mid_compare_string] +=1 #diagnostic
                                                else:
                                                    compare[mid_compare_string] =1 #diagnostic

                                                out_sam_non_0.write(read)
                                                fastQ_write(fastq, read)
                                                #if MID_Type =="Mid_found_1e" or MID_Type =="Mid_found_1e":
                                                cat1.write(read)
                                    else:
                                        fastQ_write(bad_fast, read)
                                else:
                                    fastQ_write(bad_fast, read)
                            else:
                                fastQ_write(bad_fast, read)

#stat output
logging.info(f"all_reads: {all_reads}")
logging.info(f"END_found_in_reads: {reads_past_inital_bookend_screen}")
logging.info(f"reads_with_str_end_screen: {reads_with_str_end_screen}")
logging.info(f"reads_with_mids: {reads_with_mids}")
logging.info(f"    mid_found_count: {mid_counts["MIDpattern"]}")
logging.info(f"    mid_found_e1_count: {mid_counts["MIDpattern_e1"]}")
logging.info(f"    mid_assumed_count: {mid_counts["NO_MIDpattern"]}")
logging.info(f"    mid_assumed_e1_count: {mid_counts["NO_MIDpattern_e1"]}")

logging.info(f"    reads_passing_QA: {reads_passing_QA}")

total_recovered=0
for key, value in compare.items():
    total_recovered += value

logging.info(f"total reads recovered: {total_recovered}")

logging.info(f"\n--------------------reverse read counts----------------------")
logging.info(f"    mid_found_count: {rev_mid_counts["MIDpattern"]}")
logging.info(f"    mid_found_e1_count: {rev_mid_counts["MIDpattern_e1"]}")
logging.info(f"    mid_assumed_count: {rev_mid_counts["NO_MIDpattern"]}")
logging.info(f"    mid_assumed_e1_count: {rev_mid_counts["NO_MIDpattern_e1"]}")

total_reverse =(rev_mid_counts["MIDpattern"]) + (rev_mid_counts["MIDpattern_e1"]) + (rev_mid_counts["NO_MIDpattern"]) + (rev_mid_counts["NO_MIDpattern_e1"]) + (rev_mid_counts["MIDpattern_CAA"]) + rev_mid_counts["MIDpattern_CCA"] + rev_mid_counts["MIDpattern_CAA_e2"] + rev_mid_counts["MIDpattern_CCA_e2"]

logging.info(f"total reads reverse: {total_reverse}")
logging.info(f"percentage of reads without a match: {100-(total_reverse/total_recovered)*100}")
logging.info("")
logging.info(f"MID agreed between FWD and REV reads: {agreed_mids} percemtage: {(agreed_mids/total_reverse)*100}\n")
logging.info("")
logging.info(f"mid type compare dict")
for key, value in compare.items():
    logging.info(f"{key}, {value}")
logging.info("")
logging.info(f"read 1 vs read 2 stats")
logging.info(f"no_mid_mid_PCR_err_count:{no_mid_mid_PCR_err_count}")
logging.info(f"no_mid_mid_sequencing_err_count:{no_mid_mid_sequencing_err_count}  perfect match in rev with CCG len so liklly 2 errors")
logging.info(f"Mid_e1_Mid_e1_PCR_err:{Mid_e1_Mid_e1_PCR_err} PCR error before sequencing")
logging.info(f"Mid_e1_Mid_e1_sequencing_err:{Mid_e1_Mid_e1_sequencing_err} diffrent mids suggests sequencing error cause of diffrence")
logging.info(f"no_mid_e1_mid_sequencing_err_count:{no_mid_e1_mid_sequencing_err_count}")
logging.info(f"no_mid_e1_mid_PCR_err_count:{no_mid_e1_mid_PCR_err_count}")
logging.info(f"Mid_Mid_CCG_equal:{Mid_Mid_CCG_equal}  CCG allele tag adjusted")
logging.info(f"Mid_Mid_CCG_unequal:{Mid_Mid_CCG_unequal}  CCG allele tag unchanged")
logging.info(f"Mid_e1_Mid_CCG_unequal:{Mid_e1_Mid_CCG_unequal}  CCG allele tag adjusted")
logging.info(f"Mid_e1_Mid_CCG_equal:{Mid_e1_Mid_CCG_equal}  CCG allele tag unchanged")
logging.info(f"no_mid_no_mid:{no_mid_no_mid}  true error in PCR")
logging.info(f"Mid_Mid_e1_CCG_unequal:{Mid_Mid_e1_CCG_unequal}")
logging.info(f"Mid_Mid_e1_CCG_equal:{Mid_Mid_e1_CCG_equal}\n")



print(f"finished\n")
logging.info("allele assigning complete\n")
