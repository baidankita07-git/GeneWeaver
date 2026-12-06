import json
import os
from datetime import datetime


class JSONReportExporter:

    def export(self, analysis_data, filename="crispr_report.json"):

        report = {
            "project": "GeneWeaver",
            "report_type": "CRISPR Analysis",
            "generated_at": datetime.now().isoformat(),
            "analysis_results": analysis_data
        }

        directory = os.path.dirname(filename)

        if directory:
            os.makedirs(directory, exist_ok=True)

        with open(filename, "w", encoding="utf-8") as file:
            json.dump(
                report,
                file,
                indent=4
            )

        return {
            "status": "success",
            "filename": filename
        }