import json
from pathlib import Path


class AppConfig:
    _instance = None

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super(AppConfig, cls).__new__(cls)
            cls._instance._load_config()
        return cls._instance

    def _load_config(self):
        self.config_dir = Path.home() / ".config" / "tbtools"
        self.config_file = self.config_dir / "config.json"

        self.settings = {
            "blast_db_dir": str(self.config_dir / "blast_dbs"),
            "raxml_threads": 4,
            "last_dir": str(Path.home()),
            "ncbi_email": "",
            "ncbi_api_key": "",
            "smart_max_records": 10,
            "eggnog_db_dir": str(
                Path.home() / ".local" / "share" / "gntools" / "eggnog-mapper"
            ),
        }

        if self.config_file.exists():
            try:
                with open(self.config_file, "r") as f:
                    self.settings.update(json.load(f))
            except Exception:
                pass

        self.blast_db_dir = Path(self.settings["blast_db_dir"])
        self.blast_db_dir.mkdir(parents=True, exist_ok=True)
        self.eggnog_db_dir = Path(
            self.settings.get(
                "eggnog_db_dir",
                str(Path.home() / ".local" / "share" / "gntools"
                    / "eggnog-mapper"),
            )
        )

    def set_last_dir(self, path: str):
        self.settings["last_dir"] = path
        self.save()
    
    def save(self):
        self.config_dir.mkdir(parents=True, exist_ok=True)
        with open(self.config_file, "w") as f:
            json.dump(self.settings, f, indent=4)

    def set_blast_db_dir(self, path: str):
        self.settings["blast_db_dir"] = path
        self.blast_db_dir = Path(path)
        self.blast_db_dir.mkdir(parents=True, exist_ok=True)
        self.save()

    def set_eggnog_db_dir(self, path: str):
        self.settings["eggnog_db_dir"] = str(path)
        self.eggnog_db_dir = Path(path)
        self.eggnog_db_dir.mkdir(parents=True, exist_ok=True)
        self.save()


config = AppConfig()
