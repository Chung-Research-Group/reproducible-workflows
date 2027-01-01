## Example files for LLM Fine-tuning
1. ./cif/train_list.txt : add .cif list for train
2. ./cif/test_list.txt : add .cif list for test
3. Get features : python3 code/data.py
4. Pretrain : python3 code/inference_pretrain.py 
(modify model_type & input feature)
5. ./result/ : results
6. ./code_qwen3/ : train.py, inference_train.py, and inference_pretrain.py for Qwen3-8B. 
(run these scripts from inside ./code_qwen3/)