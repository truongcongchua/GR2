import unittest
import torch

from build_variant_inputs import compare, cds_body, descriptor, DESCRIPTORS, SCALARS
from run_m6 import M6, pack, sequence_features


class VariantTests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(12);torch.set_num_threads(2)

    def test_same_composition_different_positions(self):
        ref='MACDEFGHIK';alt='MADCEFGHIK'
        torch.testing.assert_close(sequence_features(ref),sequence_features(alt))
        _,events=compare(ref,alt)
        subs=[e for e in events if e[0]=='AA_SUB']
        self.assertEqual(subs,[('AA_SUB',3,0,'C','D'),('AA_SUB',4,0,'D','C')])
        self.assertNotEqual(descriptor(subs[0],len(ref)),descriptor(subs[1],len(ref)))

    def test_synonymous_snv_and_translation_guard(self):
        ref='ATGGCTTTT';alt='ATGGCCTTT';aa='MAF'
        self.assertEqual(cds_body(ref+'TAA',aa),ref)
        self.assertEqual(cds_body('GTGGCTTTT',aa),'GTGGCTTTT')
        self.assertEqual(cds_body(ref,'MAG'),'')
        self.assertEqual(cds_body(ref+'A',aa),'')
        _,events=compare(aa,aa,ref,alt)
        self.assertEqual(events,(('NT_SNV',6,0,'T','C'),))
        self.assertEqual(len(descriptor(events[0],len(ref))),len(DESCRIPTORS))

    def test_insertion_and_ambiguous_coordinates(self):
        _,events=compare('MACDEFGHIK','MACWDEFGHIK')
        self.assertIn(('AA_INS',3,1,'-','W'),events)
        values,events=compare('MAACD','MACD')
        self.assertEqual(values[3],0.)
        self.assertEqual(events,())

    def test_codon_indels_and_terminal_state(self):
        ref='MACDEFGHIK'; dna='ATGGCTTGTGATGAATTTGGTCATATTAAA'
        insertion='ATGGCTTGTTGGGATGAATTTGGTCATATTAAA'
        _,events=compare(ref,'MACWDEFGHIK',dna,insertion)
        self.assertEqual([e for e in events if e[0]=='NT_INS'],[
            ('NT_INS',9,1,'-','T'),('NT_INS',9,2,'-','G'),('NT_INS',9,3,'-','G')])
        values,events=compare(ref,'MACDEFGHI',dna,dna[:-3])
        self.assertEqual([e for e in events if e[0]=='NT_DEL'],[
            ('NT_DEL',28,0,'A','-'),('NT_DEL',29,0,'A','-'),('NT_DEL',30,0,'A','-')])
        self.assertEqual(values[-2:],[0.,1.])
        values,events=compare('MAACD','MACD')
        self.assertEqual(values[-2:],[0.,0.])  # ambiguous: consult alignment mask
        self.assertEqual(len(values),len(SCALARS))

    def test_event_model_batching_unknown_and_gradients(self):
        def graph(event_id):
            return {'x':torch.randn(1,16),'ids':torch.ones(1,dtype=torch.long),
                'edge_index':torch.empty(2,0,dtype=torch.long),'scores':torch.empty(0,8),
                'vector':torch.tensor([1.,0.,1.]),'event_ids':torch.tensor([event_id]),
                'event_nodes':torch.tensor([0]),'event_desc':torch.tensor([descriptor(('NT_SNV',6,0,'T','C'),9)])}
        model=M6(2,3,width=8,node_dim=16,event_vocab_size=3,event_descriptor_dim=len(DESCRIPTORS)).eval()
        gs=[graph(1),graph(0)]
        batched=model(pack(gs,'cpu'))
        for i,g in enumerate(gs):
            single=model(pack([g],'cpu'))
            for a,b in zip(batched,single):torch.testing.assert_close(a[i],b[0])
        sum(t.sum() for t in batched).backward()
        self.assertGreater(model.event_embedding.weight.grad[1].abs().sum().item(),0.)
        self.assertGreater(model.event_encoder[0].weight.grad.abs().sum().item(),0.)


if __name__=='__main__':unittest.main()
