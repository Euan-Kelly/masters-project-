import regex
import argparse
import pysam
import os

Parser = argparse.ArgumentParser(description="input Parser for program to create a libray of repeat units", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
#Parser.add_argument("--SAM", required=True, help="SAM file to be investigated")
Parser.add_argument("-r", required=True, help="number of files to process numbered as eg 0_MAPQ_reads.sam-25_MAPQ_reads.sam -r 25 ")
Parser.add_argument("-d", required=True, help="output diretory")
args = Parser.parse_args()

output = args.d
if not os.path.exists(output):
    os.makedirs(output)

limit = int(args.r)

#SAM = args.SAM

#samfile = pysam.AlignmentFile(SAM, "r")

# Define fuzzy regex patterns using the regex module
endpattern = regex.compile(r'(AAA.*CCTCCTCAG){e<=1}')  # Bookends of reads start and end 
CAApattern = regex.compile(r'(CAGCAACAGCCG){e<=1}')
CCApattern = regex.compile(r'(CAGCCGCCACCG){e<=1}')  # Interstitial identifiers

Begpattern = regex.compile(r'(CTTCCAGCAG)')  # Start sequence
Begpattern_e1 = regex.compile(r'(CTTCCAGCAG){e<=1}')  # Start sequence with fuzzy match

ENDpattern = regex.compile(r'(CCGCCTCCTCAG)')  # End sequence
ENDpattern_e1 = regex.compile(r'(CCGCCTCCTCAG){e<=1}')
ENDpattern_e2 = regex.compile(r'(CCGCCTCCTCAG){e<=2}')

MIDpattern = regex.compile(r'(CAGCAACAGCCGCCACCG)')
MIDpattern_e1 = regex.compile(r'(CAGCAACAGCCGCCACCG){e<=1}')
MIDpattern_CAA = regex.compile(r'(CAG){e<=1}(CAA)(CAGCCGCCACCG){e<=1}')
MIDpattern_CAA_e2 = regex.compile(r'(CAG){e<=1}(CAA)(CAGCCGCCACCG){e<=2}')
MIDpattern_CCA = regex.compile(r'(CAGCAACAGCCG){e<=1}(CCA)(CCGCCG){e<=1}')
MIDpattern_CCA_e2 = regex.compile(r'(CAGCAACAGCCG){e<=2}(CCA)(CCGCCG){e<=1}')

NO_MIDpattern = regex.compile(r'(CAGCAGCAGCCGCCGCCG)')
NO_MIDpattern_e1 = regex.compile(r'(CAGCAGCAGCCGCCGCCG){e<=1}')

start_e1 = regex.compile(r'(CAGCAG){e<=1}')

#counts
all_reads=0
reads_past_inital_bookend_screen=0
reads_with_str_end_screen=0
reads_with_mids=0
reads_with_mids_and_tails=0
reads_passing_QA=0
mid_found_count=0
mid_assumed_count=0
mid_anchored_count=0

file_names = {i: f"{i}_MAPQ_reads.sam" for i in range(limit)}

# Open the input and output files
for i in range(0,limit):
    with pysam.AlignmentFile(f"{output}/{file_names[i]}" , "r") as samfile:
        with  pysam.AlignmentFile(F"{output}/{i}_fuzzy_filtered_reads.sam", "w", header=samfile.header) as cat1:
            for read in samfile:
                all_reads += 1
                # Perform fuzzy match using regex module
                if read.query_sequence:
                    if endpattern.search(read.query_sequence): 
                        reads_past_inital_bookend_screen+=1
                        
                        seq = read.query_sequence

                        # Find beginning match
                        beg_match = Begpattern.search(seq) or Begpattern_e1.search(seq)
                        if beg_match:
                            startindex = beg_match.start()
                        else:
                            startindex = -1  # Mark as not found

                        # Find end match and write which error level matched
                        end_match = ENDpattern.search(seq)
                        if end_match:
                            ENDindex = end_match.start()
                        else:
                            end_match = ENDpattern_e1.search(seq)
                            if end_match:
                                ENDindex = end_match.start()
                            else:
                                ENDindex = -1  # No match at all

                        # Only log data if both start and end were found
                        if startindex != -1 and ENDindex != -1:
                            reads_with_str_end_screen += 1
                            seq = seq[startindex:ENDindex+12]                        

                            MIDmatch=MIDpattern.search(seq)
                            if MIDmatch:
                                MIDindex = MIDmatch.start()
                                MID_Type= "Mid_found_0e"
                                mid_found_count += 1
                            else:
                                MIDmatch = MIDpattern_e1.search(seq)
                                if MIDmatch:
                                    MIDindex = MIDmatch.start()
                                    MID_Type= "Mid_found_1e"
                                    mid_found_count += 1
                                else:
                                    MIDmatch = MIDpattern_CAA.search(seq)
                                    if MIDmatch:
                                        MIDindex = MIDmatch.start()
                                        MID_Type= "MIDpattern_CAA"
                                        mid_anchored_count += 1
                                    else:
                                        MIDmatch = MIDpattern_CCA.search(seq)
                                        if MIDmatch:
                                            MIDindex = MIDmatch.start()
                                            MID_Type= "MIDpattern_CCA"
                                            mid_anchored_count += 1
                                        else:
                                            MIDmatch = NO_MIDpattern.search(seq)
                                            if MIDmatch:
                                                MIDindex = MIDmatch.start()
                                                MID_Type="Mid_assum_e0"
                                                mid_assumed_count+=1
                                            else:
                                                MIDmatch = NO_MIDpattern_e1.search(seq)
                                                if MIDmatch:
                                                    MIDindex = MIDmatch.start()
                                                    MID_Type="Mid_assum_e1"
                                                    mid_assumed_count+=1
                                                else:
                                                    MIDmatch = MIDpattern_CCA_e2.search(seq)
                                                    if MIDmatch:
                                                        MIDindex = MIDmatch.start()
                                                        MID_Type="MIDpattern_CCA_e2"
                                                    else:
                                                        MIDindex = -1  # No match at all
                                                    
                            if MIDindex!=-1:
                                reads_with_mids += 1
                                true_start=(start_e1.search(seq))
                                if len(true_start.group()) >6:
                                    true_start_index = (true_start.start())+1
                                else: true_start_index = (true_start.start())
                                
                                CCG_tail = seq[MIDindex+15:-9]
                                if len(CCG_tail) == 0: continue # should really be a try except block 
                                
                                reads_with_mids_and_tails += 1

                                C_percent = (CCG_tail.count("C") / len(CCG_tail)) * 100
                                G_percent = (CCG_tail.count("G") / len(CCG_tail)) * 100

                                if not (57.5 <= C_percent <= 76) or not (24 <= G_percent <= 42.9):
                                    continue
                                
                                CAG_start = seq[(true_start_index):MIDindex+3]
                                
                                if len(CAG_start) == 0: continue # should really be a try except block 
                                
                                C_percent = (CAG_start.count("C") / len(CAG_start)) * 100
                                A_percent = (CAG_start.count("A") / len(CAG_start)) * 100
                                G_percent = (CAG_start.count("G") / len(CAG_start)) * 100
                                
                                if not (24 <= C_percent <= 42.9) or not (24 <= G_percent <= 42.9) or not (24 <= G_percent <= 42.9):
                                    continue
                                
                                reads_passing_QA += 1

                                new_allel=(f"{(round(len(seq[(true_start_index):MIDindex+3])/3))}_1_1_{round(len(CCG_tail)/3)}_2")
                                quality_end =len(seq[true_start_index:-3])+true_start_index
                                quality_str = pysam.array_to_qualitystring(read.query_qualities[true_start_index:quality_end])
                                
                                if new_allel in samfile.references:
                                    read.reference_name = new_allel
                                    read.set_tag("YY", "recovered_read", value_type="Z")
                                    cat1.write(read)

print(f"all_reads: {all_reads}")
print(f"reads_past_inital_bookend_screen: {reads_past_inital_bookend_screen}")
print(f"reads_with_str_end_screen: {reads_with_str_end_screen}")
print(f"reads_with_mids: {reads_with_mids}")
print(f"reads_with_mids_and_tails: {reads_with_mids_and_tails}")
print(f"reads_passing_QA: {reads_passing_QA}")
print(f"mid_found_count: {mid_found_count}")
print(f"mid_assumed_count: {mid_assumed_count}")
print(f"mid_anchored_count: {mid_anchored_count}")
print(f"finished\n")
