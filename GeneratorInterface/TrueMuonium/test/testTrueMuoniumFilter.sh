#!/bin/bash -ex

TESTDIR=${SCRAM_TEST_PATH}

cmsRun ${TESTDIR}/testTrueMuoniumFilter_cfg.py
python3 ${TESTDIR}/checkTrueMuoniumFilter.py testTrueMuoniumFilter.root

# several threads
cmsRun ${TESTDIR}/testTrueMuoniumFilter_cfg.py --threads 4 --outputFile testTrueMuoniumFilter_mt.root
python3 ${TESTDIR}/checkTrueMuoniumFilter.py testTrueMuoniumFilter_mt.root
