import html
import inspect
import re
from collections import Counter


class LatexAnalyzerV3:
    def __init__(self, latex_file, output_file=None):
        self.latex_file = latex_file
        self.output_file = output_file
        self.latex_content = None
        self.load_file()

    def load_file(self):
        try:
            with open(self.latex_file, "r", encoding="utf-8") as file:
                self.latex_content = file.read()
        except FileNotFoundError:
            print(f"Error: {self.latex_file} not found.")

    def extract_text_from_commands(self, text):
        patterns = [
            r"\\section\*?\{([^}]*)\}",
            r"\\subsection\*?\{([^}]*)\}",
            r"\\subsubsection\*?\{([^}]*)\}",
            r"\\emph\{([^}]*)\}",
            r"\\caption\{([^}]*)\}",
        ]
        extracted_text = ""
        for pattern in patterns:
            matches = re.findall(pattern, text, re.IGNORECASE)
            extracted_text += " ".join(matches) + " "
        return extracted_text

    def strip_special_characters_and_commands(self, text):
        text_from_commands = self.extract_text_from_commands(text)
        cleaned_text = re.sub(
            r"\\[a-zA-Z]+\[[^\]]*\]\{[^}]*\}", "", text
        )  # Remove commands like \command[...] {...}
        cleaned_text = re.sub(
            r"\\[a-zA-Z]+\{[^}]*\}", "", cleaned_text
        )  # Remove commands like \command{...}
        cleaned_text = re.sub(
            r"\\[a-zA-Z]+", "", cleaned_text
        )  # Remove commands like \command
        cleaned_text = re.sub(
            r"[%$\\{}&_^#~]", "", cleaned_text
        )  # Remove special characters
        return text_from_commands + cleaned_text

    def count_characters(self):
        if self.latex_content:
            cleaned_text = self.strip_special_characters_and_commands(
                self.latex_content.lower()
            )
            return len(cleaned_text)
        return 0

    def count_words(self, text):
        words = re.findall(r"\b\w+\b", text)
        return len(words)

    def top_words(self, n=10):
        if self.latex_content:
            cleaned_text = self.strip_special_characters_and_commands(
                self.latex_content.lower()
            )
            words = re.findall(r"\b\w+\b", cleaned_text)
            word_counts = Counter(words)
            return word_counts.most_common(n)
        return []

    def count_words_and_characters_in_sections(self):
        if not self.latex_content:
            return {}

        content = self.latex_content
        sections = re.split(r"(\\section\*?\{[^}]*\})", content)
        counts = {}

        for i in range(1, len(sections), 2):
            section_title = sections[i]
            section_content = sections[i + 1]
            subsections = re.split(r"(\\subsection\*?\{[^}]*\})", section_content)

            section_words = 0
            section_characters = 0

            for j in range(1, len(subsections), 2):
                subsection_title = subsections[j]
                subsection_content = subsections[j + 1]
                subsubsections = re.split(
                    r"(\\subsubsection\*?\{[^}]*\})", subsection_content
                )

                subsection_words = 0
                subsection_characters = 0

                for k in range(1, len(subsubsections), 2):
                    subsubsection_title = subsubsections[k]
                    subsubsection_content = subsubsections[k + 1]

                    cleaned_subsubsection_content = (
                        self.strip_special_characters_and_commands(
                            subsubsection_content
                        )
                    )
                    subsubsection_word_count = self.count_words(
                        cleaned_subsubsection_content
                    )
                    subsubsection_character_count = len(cleaned_subsubsection_content)

                    counts[subsubsection_title] = {
                        "words": subsubsection_word_count,
                        "characters": subsubsection_character_count,
                    }

                    subsection_words += subsubsection_word_count
                    subsection_characters += subsubsection_character_count

                cleaned_subsection_content = self.strip_special_characters_and_commands(
                    subsection_content
                )
                subsection_word_count = self.count_words(cleaned_subsection_content)
                subsection_character_count = len(cleaned_subsection_content)

                counts[subsection_title] = {
                    "words": subsection_word_count,
                    "characters": subsection_character_count,
                }

                section_words += subsection_word_count
                section_characters += subsection_character_count

            cleaned_section_content = self.strip_special_characters_and_commands(
                section_content
            )
            section_word_count = self.count_words(cleaned_section_content)
            section_character_count = len(cleaned_section_content)

            counts[section_title] = {
                "words": section_word_count,
                "characters": section_character_count,
            }

        return counts


class DynSysChecker:
    def __init__(self, system, debug=False, verbosity=False):
        self.system = system
        self.runnable = False
        self.debug = debug
        self.verbosity = verbosity
        self.major = [None, None]

    def check_init(self):

        if not hasattr(self.system, "__init__"):
            return False

        try:
            _ = self.system()
        except TypeError as e:
            print(e)
            return False
        self.runnable = True
        return True

    def check_components(self):

        if not hasattr(self.system, "components"):
            return False

        if self.runnable:
            try:
                comp = self.system().components
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                comp = self.system.components
            except Exception as e:
                print(e)
                return False
        if self.verbosity is True:
            return comp
        elif self.verbosity == "basic":
            comp = (
                str(self.system.components.values())
                .replace("dict_values([", "")
                .replace("])", "")
            )
            return comp
        else:
            return True

    def check_default_data(self):

        if not hasattr(self.system, "get_default_data"):
            return False

        if self.runnable:
            try:
                def_data = self.system().get_default_data()
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                def_data = self.system.get_default_data()
            except Exception as e:
                return False
        if self.verbosity is True:
            return def_data
        elif self.verbosity == "basic":
            if self.major[0] != "check_numerical_data":
                data_num = len(self.system().get_numerical_data().keys())
            else:
                def_data = self.major[1]
            def_data = len(def_data.keys())
            if data_num > def_data:
                res = f"{str(def_data)} of {str(data_num)}"
            else:
                res = f"{str(data_num)} of {str(def_data)}"
            self.major[0] = "check_default_data"
            self.major[1] = def_data
            return res
        else:
            return True

    def check_numerical_data(self):

        if not hasattr(self.system, "get_numerical_data"):
            return False

        if self.runnable:
            try:
                data_num = self.system().get_numerical_data()
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                data_num = self.system.get_numerical_data()
            except Exception:
                return False
        if self.verbosity is True:
            return data_num
        elif self.verbosity == "basic":
            if self.major[0] != "check_default_data":
                def_data = len(self.system().get_default_data().keys())
            else:
                def_data = self.major[1]
            data_num = len(data_num.keys())
            if data_num > def_data:
                res = f"{str(def_data)} of {str(data_num)}"
            else:
                res = f"{str(data_num)} of {str(def_data)}"
            self.major[0] = "check_numerical_data"
            self.major[1] = data_num
            return res
        else:
            return True

    def check_symbols_description(self):

        if not hasattr(self.system, "symbols_description"):
            return False

        if self.runnable:
            try:
                sym_desc = self.system().symbols_description()
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                sym_desc = self.system.symbols_description()
            except Exception:
                return False
        if self.verbosity is True:
            return sym_desc
        elif self.verbosity == "basic":
            if self.major[0] != "check_unit_dict":
                unit_dict = len(self.system().unit_dict().keys())
            else:
                unit_dict = self.major[1]
            sym_desc = len(sym_desc.keys())
            if sym_desc > unit_dict:
                res = f"{str(unit_dict)} of {str(sym_desc)}"
            else:
                res = f"{str(sym_desc)} of {str(unit_dict)}"
            self.major[0] = "check_symbols_description"
            self.major[1] = sym_desc
            return res
        else:
            return True

    def check_unit_dict(self):

        if not hasattr(self.system, "unit_dict"):
            return False

        if self.runnable:
            try:
                unit_dict = self.system().unit_dict()
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                unit_dict = self.system.unit_dict()
            except Exception:
                return False
        if self.verbosity is True:
            return unit_dict
        elif self.verbosity == "basic":
            if self.major[0] != "check_symbols_description":
                sym_desc = len(self.system().symbols_description().keys())
            else:
                sym_desc = self.major[1]
            unit_dict = len(unit_dict.keys())
            if sym_desc > unit_dict:
                res = f"{str(unit_dict)} of {str(sym_desc)}"
            else:
                res = f"{str(sym_desc)} of {str(unit_dict)}"
            self.major[0] = "check_unit_dict"
            self.major[1] = unit_dict
            return res
        else:
            return True

    def check_equation(self):

        if self.runnable:
            try:
                equ = self.system()._eoms[0]
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                equ = self.system._eoms[0]
            except Exception:
                return False
        if self.verbosity == True:
            return equ
        elif self.verbosity == "basic":
            return True
        else:
            return True

    def check_picture(self):

        if self.runnable:
            try:
                pic = self.system()._as_picture()
                # pic = self.system().preview(example = 'detail_real_name');
            except Exception as e:
                if self.debug:
                    print(e)
                return False
        else:
            try:
                pic = self.system._as_picture()
                # pic = self.system.preview(example = 'detail_real_name');
            except Exception:
                return False
        if self.verbosity:
            return True
        elif self.verbosity == "basic":
            return True
        else:
            return True


class DynsysCheckerTable:

    def __init__(self, system, verbosity=False, format_for_latex=False):
        import pandas as pd

        initial_data = {
            "System Name": [],
            "Init": [],
            "Components": [],
            "Default Data": [],
            "Numerical Parameters": [],
            "Symbols Description": [],
            "Units": [],
            "Equation": [],
            "Picture": [],
            "Result": [],
        }

        self.df = pd.DataFrame(initial_data)
        pd.set_option("display.max_colwidth", 0)
        # pd.set_option('future.no_silent_downcasting', True)

        self.verbosity = verbosity
        self.format_for_latex = format_for_latex

        if isinstance(system, __builtins__.__class__):
            self.list_from_Modulestructure(system)
        elif isinstance(system, str):
            self.list_from_Modulestructure(system)
        elif isinstance(system, list):
            self.table_loop(system)
        else:
            self.system = system
            self.table_append(system)

    def list_from_Modulestructure(self, path):
        from dynpy.utilities.creators import ModuleStructure

        lst = ModuleStructure(path).get_classes()

        import importlib

        for element in lst:
            m = importlib.import_module(element[0])
            tmp = getattr(m, element[1])
            self.table_append(tmp())

    def table_append(self, sys):

        import pandas as pd

        try:
            self.df
        except:
            self.init_table()

        param = DynSysChecker(sys, verbosity=self.verbosity)

        if self.format_for_latex:
            new_row = {
                "System Name": sys.__class__.__name__,
                "Init": param.check_init(),
                "Components": str(param.check_components()).replace(
                    "_", "\\textunderscore"
                ),
                "Default Data": str(param.check_default_data()).replace(
                    "_", "\textunderscore"
                ),
                "Numerical Parameters": str(param.check_numerical_data()).replace(
                    "_", "\\textunderscore"
                ),
                "Symbols Description": str(param.check_symbols_description()).replace(
                    "_", "\\textunderscore"
                ),
                "Units": str(param.check_unit_dict()).replace("_", "\\textunderscore"),
                "Equation": str(param.check_equation()).replace(
                    "_", "\\textunderscore"
                ),
                "Picture": str(param.check_picture()).replace("_", "\\textunderscore"),
                "Result": [],
            }
        else:
            new_row = {
                "System Name": sys.__class__.__name__,
                "Init": param.check_init(),
                "Components": param.check_components(),
                "Default Data": param.check_default_data(),
                "Numerical Parameters": param.check_numerical_data(),
                "Symbols Description": param.check_symbols_description(),
                "Units": param.check_unit_dict(),
                "Equation": param.check_equation(),
                "Picture": param.check_picture(),
                "Result": [],
            }
        if False in new_row.values():
            res = "To Improve"
        else:
            res = "Correct"
        self.df = pd.concat([self.df, pd.DataFrame([new_row])], ignore_index=True)
        self.df.loc[self.df.index[-1], "Result"] = res

    def table_loop(self, sys):
        for element in sys:
            self.table_append(element)

    def get_table(self):
        return (
            self.df.replace({1.0: True, 0.0: False})
            .replace({True: "Correct", False: "To Improve"})
            .replace({"True": "Correct", "False": "To Improve"})
        )


class AiInterface:
    """
    This class provides the interface to communicate with the generative artificial intelligence model to perform given tasks.

    ----
    Example:

        >>>from dynpy.utilities.tools import AiInterface

        >>>api_key = “your_api_key”
        >>>ai_chat = AiInterface(api_key)
        >>>prompt = “your_prompt”

        >>>result = ai_chat.chat(prompt)
        >>>display(AiInterfaceOutput(result))

    """

    def __init__(self, api_key):

        import google.generativeai as genai

        genai.configure(api_key=api_key)

        # Create the model
        generation_config = {
            "temperature": 1.9,
            "top_p": 0.95,
            "top_k": 48,
            "max_output_tokens": 8192,
            "response_mime_type": "text/plain",
        }

        self.model = genai.GenerativeModel(
            model_name="gemini-2.0-flash-exp",
            generation_config=generation_config,
        )

    def chat(self, prompt):

        chat_session = self.model.start_chat(history=[])

        response = chat_session.send_message(prompt)

        return response.text



class ChatBotInterface:
    """
    Provides simple interface for connection with popular chats e.g. Slack or Teams
    """
    _token = "xoxb-"
    _user_id = "U060ZRRTK8V"
    _message= "default_message"

    def __init__(self, token=None, user_id=None, message=None):

        try:
            import subprocess
            wynik_nazwa = subprocess.run(
                ["git", "config", "--global", "user.name"], 
                capture_output=True, text=True, check=True
            )
            self._user_name = wynik_nazwa.stdout.strip()

        except FileNotFoundError:
            print("Błąd: Git nie jest zainstalowany na tym komputerze lub nie jest dodany do PATH.")
            return None
        except subprocess.CalledProcessError:
            print("Błąd: Nie znaleziono globalnej konfiguracji Gita (user.name / user.email).")
            return None

        self._message = f"{self._user_name}: {self._message}"
        if token is not None:
            self._token = token
        if user_id is not None:
            self._user_id = user_id
        if message is not None:
            self._message = f"{self._user_name}: {message}"


    def post_on_slack(self):
        import requests
        url = "https://slack.com/api/chat.postMessage"
        
        headers = {
            "Authorization": f"Bearer {self._token}",
            "Content-Type": "application/json"
        }
        payload = {
            "channel": self._user_id, 
            "text": self._message
        }
        response = requests.post(url, headers=headers, json=payload, verify=False)
        data = response.json()
        if data.get("ok"):
            print("Message sent succesfully!")
        else:
            print(f"Error occured: {data.get('error')}")

    def post_commit(self, issue_no=None, commit_id=None, description=None,library=None):

        if library is None:
            library='DynPy'
        self._message = (
            f"{self._user_name} just committed in {library}."
            f"{f' Commit ID: {commit_id}' if commit_id else ''}"
            f"{f' Issue no. #{issue_no}' if issue_no else ''}"
            f"{f' Description: {description}' if issue_no else ''}"
        )
        return self.post_on_slack()

class ProjectSettings:
    """
    This class provides the interface to manage project settings and configurations.
    """

    def __init__(self, project_name, project_path):
        self.project_name = project_name
        self.project_path = project_path
        self.settings = {}

#1231
class ObjectDescription:
    """
    Helper class that provides a description of a class, function, method, or property for documentation purposes.

    The description includes the object's name, qualified name, type, module,
    source file and line, signature, docstring, and whether it is a class
    method. For properties, source information comes from the getter when
    available. Modules and other objects can also be described.

    Parameters
    ----------
    obj : object
        Python object to describe.

    Example
    -------
    >>> from dynpy.management.projects import Issue
    >>> description = ObjectDescription(Issue.from_github)
    >>> description._info()["is_classmethod"]
    True
    """

    def __init__(self, obj):
        self.obj = obj


    @property
    def description_dict(self):
        """
        Provides a dictionary with a description and classification of the object.

        Returns
        -------
        dict
            Description and classification of the object.

        Raises
        ------
        NotImplementedError
            The method is a prototype and has not been implemented yet.
        """
        raise NotImplementedError("Object description retrieval is not implemented yet.")

    def __str__(self):
        return "\n".join(
            f"{key}: " + str(value).replace("\n", "\n  ")
            for key, value in self._info().items()
        )

    def __repr__(self):
        info = self._info()
        name = info["qualified_name"]
        module = info["module"]
        bound_instance_method = (
            inspect.ismethod(self.obj) and not inspect.isclass(self.obj.__self__)
        )
        if info["type"] == "module" and all(
            part.isidentifier() for part in name.split(".")
        ):
            reference = name
        elif (
            module
            and all(part.isidentifier() for part in module.split("."))
            and all(part.isidentifier() for part in name.split("."))
            and not bound_instance_method
        ):
            reference = f"{module}.{name}"
        else:
            reference = repr(self.obj)
        return f"{type(self).__name__}({reference})"

    def _repr_markdown_(self):
        def escape(value):
            return (
                html.escape(str(value), quote=False)
                .replace("\\", "\\\\")
                .replace("|", "\\|")
                .replace("\r\n", "\n")
                .replace("\r", "\n")
                .replace("\n", "<br>")
            )

        rows = ["| Field | Value |", "| --- | --- |"]
        rows.extend(
            f"| {escape(key)} | {escape(value)} |"
            for key, value in self._info().items()
        )
        return "\n".join(rows)

    def _object_type(self, target, qualified_name):
        if isinstance(self.obj, property):
            return "property"
        if inspect.isclass(target):
            return "class"
        if inspect.ismethod(target) or (
            inspect.isfunction(target)
            and "." in qualified_name
            and ".<locals>." not in qualified_name
        ):
            return "method"
        if inspect.isfunction(target):
            return "function"
        if inspect.ismodule(target):
            return "module"
        return "object"

    def _is_classmethod(self):
        if isinstance(self.obj, classmethod):
            return True
        if not (inspect.ismethod(self.obj) and inspect.isclass(self.obj.__self__)):
            return False
        return any(
            isinstance(member, classmethod) and member.__func__ is self.obj.__func__
            for owner in self.obj.__self__.__mro__
            for member in vars(owner).values()
        )

    def _info(self):
        """
        Return a dictionary describing the object.

        Source information and signatures that cannot be inspected are None;
        their reasons are recorded in the ``unavailable`` dictionary. Method
        detection for unbound functions uses their qualified names.
        """
        if isinstance(self.obj, classmethod):
            target = self.obj.__func__
        elif isinstance(self.obj, property) and self.obj.fget is not None:
            target = self.obj.fget
        else:
            target = self.obj
        name = getattr(target, "__name__", None)
        if name is None:
            name = str(target)
        qualified_name = getattr(target, "__qualname__", name)
        module = target.__name__ if inspect.ismodule(target) else getattr(
            target, "__module__", None
        )
        unavailable = {}

        def inspect_value(field, operation):
            try:
                value = operation()
            except (TypeError, ValueError, OSError) as exc:
                unavailable[field] = str(exc) or type(exc).__name__
                return None
            if value is None:
                unavailable[field] = f"{field} is not available"
            return value

        source_file = inspect_value("file", lambda: inspect.getsourcefile(target))
        line = inspect_value("line", lambda: inspect.getsourcelines(target)[1])
        signature = inspect_value("signature", lambda: str(inspect.signature(target)))

        return {
            "name": name,
            "qualified_name": qualified_name,
            "type": self._object_type(target, qualified_name),
            "is_classmethod": self._is_classmethod(),
            "module": module,
            "file": source_file,
            "line": line,
            "signature": signature,
            "docstring": inspect.getdoc(self.obj if isinstance(self.obj, property) else target),
            "unavailable": unavailable,
        }
