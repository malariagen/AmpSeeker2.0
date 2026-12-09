FROM gcr.io/malariagen-jupyterhub/malariagen-pipelines/ampseeker:terrav1.0
COPY docs/ampseeker-results /opt/AmpSeeker/docs/ampseeker-results
COPY workflow/notebooks /opt/AmpSeeker/workflow/notebooks
