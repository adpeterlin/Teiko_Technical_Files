.PHONY: setup pipeline dashboard

setup:
	python3 -m pip install --upgrade pip
	python3 -m pip install -r requirements.txt

pipeline:
	python3 load_data.py
	python3 analysis_pipeline.py

dashboard:
	streamlit run app.py --server.port 8501 --server.address 0.0.0.0
