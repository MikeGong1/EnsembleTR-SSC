from ensembletr import utils

def test_EHScore():
	score = utils.GetEHScore("14-14/14-14", "14/14", 2)
	assert(score == 1)

def test_all_possible_seqs():
	assert(utils.GetAllPossibleSequences("R") == ['A', 'G'])
	assert (utils.GetAllPossibleSequences("M") == ['A', 'C'])
	assert (utils.GetAllPossibleSequences("TM") == ['TA', 'TC'])
	assert (sorted(utils.GetAllPossibleSequences("BG")) == sorted(['CG', 'GG','TG']))
	assert (len(utils.GetAllPossibleSequences("BGRR")) == 12)
	assert (len(utils.GetAllPossibleSequences("BGBB")) == 27)
	assert ('CGGA' in utils.GetAllPossibleSequences("BGDH"))
	assert (utils.GetAllPossibleSequences('AGTT') == ['AGTT'])

test_all_possible_seqs()